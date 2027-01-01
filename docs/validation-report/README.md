# Validation report

This report says how far the results of this code can be trusted, and where they cannot. It is written for someone who knows
finite elements, blade element momentum (BEM) theory and aeroelasticity, and has not seen the project before.

The code couples a composite shell model of a wind turbine blade to a BEM model of the rotor. An error in the final number, say
the torque of the flexible rotor, could come from the element, the laminate, the blade model, the aerodynamics or the exchange
between them. The evidence is therefore built in levels, each resting on the one below.

1. **Elements.** Do the shell elements reproduce published benchmarks and closed forms?
2. **Linear solver and laminates.** Do assembled structures, isotropic and composite, agree with theory and with a second code?
3. **Blade structure.** Does the shell model of a full blade agree with a second shell code and with the reference beam models?
4. **Rigid-rotor aerodynamics.** Does the BEM model agree with OpenFAST when the blades do not deform?
5. **Analytic aeroelastic cases.** Does the coupled machinery find the right answer where the answer is known exactly?
6. **The coupled rotor.** Does the flexible rotor agree with independent aeroelastic codes in steady wind?
7. **Wind shear.** Does it also respond correctly when the load changes during each revolution?
8. **Large deflection.** How much does the linear blade model leave out? *Attempted, not answered.*

## What this evidence is, and what it is not

**The blade and rotor comparisons are between codes. None uses a measurement.** The IEA 15, 22 and 3.4 MW turbines are reference designs, published as data files. We know of no test of these blades at full scale and have used none, and no exact solution
exists for them. So we have nothing that could tell us which code is right about such a blade.

| Compared with | Levels | What agreement shows | What it cannot show |
|---|---|---|---|
| Exact solutions | 1, 2, 5 and published benchmarks | the equations are solved correctly for that problem | that the same holds for every feature of a full blade |
| Another code with the same kind of model (CalculiX, AeroDyn) | 2, 3, 4 | the two implementations agree | an error of theory common to both |
| Another code with a different model (OpenFAST with a beam, a published study) | 3, 6, 7 | two descriptions lead to similar loads and deflections | that either of them describes a real rotor |

Three rules follow, and the chapters keep to them.

- **A difference is not automatically our error.** It can come from this code, from the reference or its input data, or from the comparison. Each chapter says which, where we could find out, and says so where we could not. "Error" in the
  tables means the difference from the reference.
- **Agreement is not proof.** Two codes can agree by a cancellation, as our earlier twist reading did in chapter 6, or share an assumption.
- **"Validated" is used here in this limited sense:** compared with exact solutions or independent codes, within a tolerance fixed beforehand. In the stricter usage of engineering standards, where validation means comparison with
  experiments, this work is verification and code-to-code comparison, and the validation of the blade and rotor model is still to be done. The only measurements used are those of four small glass beams
  ([chapter 1](01-elements.md#beams-tested-in-a-laboratory)).

## Result in one table

A comparison passes when its relative error is within 5 %, unless a tighter tolerance is stated. **The 5 % is our own choice, not a standard, and it means two things.** At levels 1, 2 and 5 the
answer is known, and a larger error on a converged mesh would be a mistake in the code: there it is a strict limit. For the blade and the rotor, levels 3, 6 and 7, two different models are compared and must differ somewhat. There it is only a mark of
closeness: "fail" means "not close, look for the cause", and "pass" does not mean "right". [Chapter 9](09-other-studies.md#how-we-judge-a-difference) gives the full rule. The tolerance was not adjusted to the result. At level 7 a comparison has two parts, amplitude within 5 % and phase within 2.9 deg, and both must hold; the
table gives the worst error in amplitude.

<!-- table: summary -->

| Level | What is tested | Reference | Comparisons | Worst error, % | Tolerance, % | Result |
|---|---|---|---:|---:|---:|---|
| 1 | Shell elements | published benchmarks, closed forms | 165 | 51.63 | 5 or less | **fail** |
| 1 | Curved shells on coarse meshes, 4 and 8 elements per side | published element | 4 | 26.30 | 5 | 4 of 4 fail |
| 2 | Linear solver and laminates | closed forms, CalculiX | 140 | 3.65 | 5 or less | pass |
| 3 | Blade against a second shell code, three blades | CalculiX, same mesh | 36 | 1.22 | 1 | 1 of 36 fail |
| 3 | Blade sections, IEA 15 MW | BeamDyn deck | 5 | 8.41 | 5 | 4 of 5 fail |
| 3 | Blade deflections, IEA 15 MW | BeamDyn | 7 | 10.46 | 5 | 2 of 7 fail |
| 3 | Blade torsion under a tip moment, three blades | BeamDyn decks | 3 | 76.60 | 5 | 3 of 3 fail |
| 3 | Blade frequencies, IEA 15 MW | BeamDyn | 10 | 7.17 | 5 | 3 of 10 fail |
| 3 | IEA 22 MW and 3.4 MW blades: mass, modes, deflections | their BeamDyn decks | 18 | 31.33 | 5 | 7 of 18 fail |
| 3 | Deflections of the three blades | BeamDyn with SONATA sections | 24 | 31.78 | 5 | 11 of 24 fail |
| 4 | Rigid rotor, thrust and torque | OpenFAST AeroDyn | 22 | 1.23 | 1.5 | pass |
| 4 | Rigid rotor, performance table | WISDEM (same method, not independent) | 14 | 3.29 | 5 | agrees, not counted as validation |
| 5 | Rotating beam, frequencies | beam equation | 2 | 0.59 | 2 | pass |
| 5 | Torsional divergence, two-way | closed form | 6 | 4.37 | 2 to 10 | pass |
| 6 | Coupled rotor: power, torque, thrust, tip deflections | OpenFAST with BeamDyn | 10 | 9.66 | 5 | 2 of 10 fail |
| 6 | Coupled rotor: section twist at 0.6 and 0.8 R | OpenFAST with BeamDyn | 4 | 54.90 | 5 | 4 of 4 fail |
| 6 | Coupled and rigid rotor, no tilt or cone, with weight | Zhou et al. 2025 | 14 | 14.71 | 5 | 2 of 14 fail |
| 7 | Rigid blade in wind shear, one airfoil model | AeroDyn, quasi-steady airfoils | 2 | 1.61 | 5 and 2.9 deg | pass |
| 7 | Rigid blade in wind shear, different airfoil models | AeroDyn, unsteady airfoils | 2 | 2.25 | 5 and 2.9 deg | 2 of 2 fail, by phase |
| 7 | Coupled rotor in wind shear: oscillating torque, thrust, flap | OpenFAST, unsteady airfoils | 6 | 24.85 | 5 and 2.9 deg | 4 of 6 fail |

<!-- end table -->

![Worst error of each group divided by its tolerance](figures/overview.png)

**What passes.** The solver, the rigid-rotor aerodynamics and the analytic aeroelastic cases pass every test, and the elements all but two of 159.
On the reference blades the shell model agrees with CalculiX, an independent shell code, within 1 % in 35 of 36 comparisons.

**What does not.** The quadrilateral is too stiff on coarse curved meshes, by up to 26 %, and by up to 52 % on very thin shells that are curved in two directions and meshed with distorted
elements. It converges to the right answer as the mesh is refined. The cause is the term that gives stiffness to the rotation about the normal, and it changes the blade by 0.3 % at most ([chapter 1](01-elements.md#why-the-quadrilateral-starts-so-stiff)).
In the blade structure nearly all failures are against *beam* models of the same blade. The most important
is torsion: under a tip moment the shell twists 17.64 % more than its reference beam on the 15 MW blade,
18.51 % more on the 22 MW blade and about 77 % more on the 3.4 MW blade. The 3.4 MW blade also fails most deflections.
[Chapter 3](03-blade-structure.md) gives the size and origin of each failure, and its effect on rotor torque and thrust where that
was measured: below 1 % at the rated point of the 15 MW rotor.

**The coupled rotor passes in part.** At rated wind its mean power, torque, thrust and edgewise tip deflection are within 5 % of OpenFAST. The flapwise tip deflection is 9 % to 10 % too large, because
the sections twist 0.5 to 0.8 deg less nose-down and the blade keeps more load. An earlier way of reading the twist gave 4.4 % in flap, by two errors that partly cancelled; we replaced it. Against a published
second study the edgewise deflection is 14.7 % too large, because of different blade data, different loads or both, which we could not separate. [Chapter 6](06-coupled-rotor.md) gives the details.

**The coupled rotor fails in wind shear.** The part of the load that oscillates once per revolution is 14 % too large in thrust and 25 % too large in
flapwise deflection, on both meshes. The torque passes only because two differences cancel. With rigid blades and the same kind of airfoil model the comparison
succeeds, so the cause is in the flexible blade: its sections twist nose-up with the load, which those of the reference do not. This twist, and the larger flapwise motion that follows mostly from it, explain the gap in the loads.
Do not use this version for fatigue or other periodic loads. [Chapter 7](07-wind-shear.md) gives the details.

**What the linear blade leaves out.** A nonlinear calculation with the same shell, separate from the coupled solver, changes the twist as a nonlinear beam does: it reverses its sign under a change of the edgewise load and adds nose-down twist under
the mean load. So a large part of the two errors above comes from linear theory. Where the nonlinear shell and the beam still differ, the causes are known: the sections of the shell change shape, by buckling near the tip and without it near the root, which a beam cannot do, and the beam reference has a small numerical error near the tip. Without them the two models agree, on the mesh where this was tested, within 4 % under
a change of the edgewise load, and within 0.03 deg under the mean load, from 0.4 R outwards. [Chapter 8](08-nonlinear-blade.md) gives the details.

## Chapters

| Chapter | Content |
|---|---|
| [1. Shell elements](01-elements.md) | published benchmarks, large rotations, buckling, mass |
| [2. Linear solver and composites](02-linear-solver-and-composites.md) | laminates, closed sections, ply stress, vibration |
| [3. Blade structure](03-blade-structure.md) | the IEA 15 MW blade, then the 22 MW and 3.4 MW blades |
| [4. Rigid-rotor aerodynamics](04-rigid-rotor-aerodynamics.md) | thrust, torque and span loads against AeroDyn |
| [5. Analytic aeroelastic cases](05-analytic-aeroelastic-cases.md) | time integration, rotating beam, torsional divergence |
| [6. The coupled rotor](06-coupled-rotor.md) | steady state at rated wind against OpenFAST and a published study |
| [7. Wind shear](07-wind-shear.md) | loads and deflections that oscillate once per revolution, against OpenFAST |
| [8. The blade at large deflection](08-nonlinear-blade.md) | the same shell with large rotations: the twist that the linear solver misses |
| [9. Other studies](09-other-studies.md) | what published work with other codes, and some tests, say about our differences |

The chapter on large deflection has no row in the table above, because it studies a separate calculation and not the coupled solver. It does not validate the coupled solver for a blade at large deflection.

## Kinds of reference

Not all agreement is worth the same, so each table names its reference.

- **Closed form.** An exact or textbook solution. It decides on its own.
- **Published result.** A number printed in a paper for the same element or problem.
- **Reference model.** The OpenFAST input files released with a reference turbine. Agreement shows that the code describes the
  same turbine, not that the turbine was measured.
- **Second code.** CalculiX, on the same mesh. It separates mistakes in this code from limits of shell theory: if both shells
  differ from a beam in the same way, the code is not the cause.
- **Second aeroelastic code.** OpenFAST, or a published study, for the coupled rotor. Both models are approximate, so agreement supports both and a
  difference does not say which is wrong.

No comparison in these chapters uses a measurement on a real blade or rotor.

## How to read the plots

- Most plots show the result and the reference together, along the span or against mesh size, so that a local error is visible
  even where an average looks good.
- Green areas are the accepted tolerance. In plots of *error divided by tolerance*, the limit is the vertical line at 1.
- In chapter 7 the accepted region is a rectangle in the plane of amplitude and phase.
- Signed errors are this code minus the reference, over the reference. A positive deflection error means the shell is softer.
- Circles are passes; crosses and hatched red bars are failures.
- Meshes named N15, N20 or N30 have that many elements along the local chord.

## Data and reproduction

Every number in a table or plot is in [`data/`](data/). The scripts rebuild the report from the repository root:

```bash
python docs/validation-report/extract_data.py          # data files and tables
python docs/validation-report/make_figures.py          # figures
python docs/validation-report/extract_data.py --check  # tables match the data, links resolve
```

`extract_data.py --rerun` also repeats the shorter measurements; it needs CCBlade and OpenFAST 5.0.0. Each chapter ends with the
commands that repeat its tests.
