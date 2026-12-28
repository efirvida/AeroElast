# Theory

A long wind turbine blade bends by more than ten metres at rated wind speed, and it twists while it bends. The bending
shortens the rotor and tilts its loads; the twist changes the angle of attack, and with it the load that caused the
twist. AeroElast computes that equilibrium, and the motion around it, with a **shell** model of the blade coupled to a
**blade element momentum** (BEM) model of the rotor.

These chapters explain the model that the code solves. Each one starts from the physical question, gives the equations,
says where they are implemented, and ends with what they leave out. You should know finite elements and BEM theory; you
do not need to know the code.

## Chapters

| Chapter | Question it answers |
|---|---|
| [Shells](shells.md) | How are the blade's thin composite walls represented? |
| [Rotating frame](rotating-frame.md) | Which equation of motion is integrated, and how does rotation enter it? |
| [Aerodynamics](aerodynamics.md) | How are the loads computed, what does the BEM learn from the deformed blade, and how do loads reach the mesh? |
| [Coupling](coupling.md) | How do the two solvers reach equilibrium within a time step? |
| [Known limits](limits.md) | Where does the model stop being valid, with numbers? |

The element and material chapters have detailed companions that trace the code to published equations:
[shell elements](../formulations/shell-elements.md) and [materials](../formulations/materials.md).

## The model in one picture

```mermaid
flowchart LR
    B["BEM rotor model<br/>(CCBlade)"]
    P(["preCICE<br/>implicit iterations"])
    S["Shell blade<br/>rotating frame, Newmark"]
    B -- "nodal forces" --> P --> S
    S -- "displacement, velocity,<br/>rotor speed, rotor angle" --> P --> B
```

One blade is modelled with shells. The aerodynamic model represents the whole rotor, with all its blades, and gives the
load of the modelled one. A CFD solver can take the place of the BEM on the other side of preCICE; these chapters
describe the BEM case.

## Frames

The structure is described in a frame that turns with the blade. These are the conventions of the blade mesh and of the
validated cases:

| Direction | Mesh axis | Positive sense |
|---|---|---|
| Span | $+z$ | root to tip |
| Rotor axis, flap | $+y$ | downwind |
| Tangential, edge | $+x$ | leading edge, the sense of rotation |
| Rotor speed $\omega$ | about $+y$ | carries the leading edge forward |
| Prebend, precone | | negative = tip upwind |
| Tilt | | negative = rotor facing up, for an upwind machine |
| Azimuth $\psi$ | about the rotor axis | $0$ = blade pointing up, grows with rotation |

**Always set `rotation_axis` in both input files.** The defaults differ between parts of the code: $x$ in the solver
configuration ([`RotorConfig`](../../src/aeroelast/core/config.py)), $y$ in the BEM participant
([`_parse_rotation_axis`](../../src/aeroelast/solvers/bem/fsi_participant.py)), and $z$ in the rotor solver when it is
built directly ([`rotor.py`](../../src/aeroelast/solvers/fsi/rotor.py)).

## Assumptions of the whole model

| Assumption | Consequence | Where it matters |
|---|---|---|
| Small strains and small rotations in the structure | stiffness is constant; no geometric nonlinearity of bending or section twist | tip deflections above roughly 10 % of span; section twist outboard ([limits](limits.md)) |
| Stiffening comes from the centrifugal load only | the aerodynamic load does not change the stiffness | strongly loaded thin panels |
| Rotation is treated in a rotating frame | the mesh never turns; inertial terms appear instead | exact for the linear problem |
| Lumped mass | mass and inertial terms are diagonal or node by node | high-frequency modes on coarse meshes |
| Rayleigh damping | damping ratio is prescribed at two modes only | modes far from those two |
| One blade is modelled; its root is clamped | no coupling through hub, shaft or tower | whole-turbine modes, multi-blade modes |
| Blades are identical and the response is periodic | rotor torque is rebuilt from one blade | start-up, gusts, faults |
| Quasi-steady BEM | no dynamic stall, no dynamic inflow | fast changes of wind, pitch or blade motion |
| Each annulus is independent; the airfoil shape is fixed | deformation acts through twist and position only | cross-section distortion |
| Constant hub wind speed with a power-law shear | no turbulence, no gusts | load spectra, fatigue |
| No tower in the aerodynamics | no tower shadow | the load pulse at each tower passage |

If you read only one more page, read [Known limits](limits.md).
