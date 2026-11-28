"""Does bending leak into the production section rotation?  (``BEMFSIParticipant._section_rotation``)

L3 v2 closure S35 (d), T55 (``odd/tasks/l3-v2-closure.md`` P7-7): the production twist is the antisymmetric part of an
affine fit of each strip ring's in-plane displacement about global +z.  A ring that is not exactly perpendicular to +z
(sweep, prebend slope x chordwise position) maps a rigid *bending* rotation into in-plane displacement and so into a
spurious twist.  No test applied a bending rotation to the production rings.

Field and expectation: ``u = phi e x (X - X0)`` (the linearised rigid rotation, X0 = origin) for ``e = ex`` (flapwise
bending slope: the tip moves along y) and ``e = ey`` (edgewise bending slope), on the production rings of the L5 coupling
mesh (gmsh chord-scaled N20 AR 1, ``cases/l5_oneway_rated/fluid/fluid.yaml``), with ``phi = 0.3 rad`` (the order of the
rated tip slope: tip flap 18.7 m over the outer span).  A rigid rotation carries no torsion: **expected section rotation 0**.
The value read is the leak, reported per strip (deg).  For a planar ring ``Z = a x + b y + c`` it is analytic: ``-a phi / 2``
for ``ex``, ``-b phi / 2`` for ``ey``; the test prints that formula (from the least-squares plane of each ring) beside the
measured value to attribute the leak to ring tilt, and asserts only the bound below.

Tolerance, written before the first run (AGENTS.md rule 2): **0.05 deg** per strip, max over strips and both axes.
Justification: the smallest twist effect the L5 verdicts distinguish is the 0.04 pp that L47 measured as the difference
between two section-rotation readings (about 0.7 % of the 3.2 deg tip twist), and the audit estimate of this leak is
<= 0.1 deg; a leak above 0.05 deg is therefore of the order of what the thesis comparison resolves, and a leak below it is
not.  Exceeding it is a finding about the production estimator (reported, not fixed here, and not a reason to widen the
band).  Strips for which production reads ``None`` (no 2-D section) are listed and excluded: they keep their reference
twist and read no rotation at all.

Mesh: the production coupling mesh, N20 AR 1; the leak is a purely geometric property of the ring planes, but it is
read on that mesh and says nothing about other meshes.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT / "tools"))

PHI = 0.3  # rad, order of the rated tip slope
TOL_DEG = 0.05  # per strip, see the module docstring


@pytest.fixture(scope="module")
def prod():
    import l7a_common as c

    cfg, cmesh, viz, _ = c.load_coupling()
    return c.make_participant(cfg, cmesh, viz, None)


@pytest.mark.parametrize("axis_name, axis, slope_index", [("ex", (1.0, 0.0, 0.0), 0), ("ey", (0.0, 1.0, 0.0), 1)])
def test_rigid_bending_rotation_reads_no_section_rotation(prod, axis_name, axis, slope_index):
    import l7a_common as c

    leak = np.rad2deg(c.bending_leak(prod, axis, PHI))
    z = c.ring_z(prod)
    slopes = np.array([c.ring_plane_slopes(prod._ref_coords[np.asarray(r)])[slope_index] for r in prod._strip_ring_indices])
    predicted = np.rad2deg(-0.5 * PHI * slopes)
    ok = np.isfinite(leak)
    worst = int(np.nanargmax(np.abs(leak)))
    print(f"\n[bending leak, rotation about {axis_name}, phi = {PHI} rad, {len(z)} strips, {int((~ok).sum())} without a reading]")
    print("  strip     z[m]   leak[deg]  planar-ring formula[deg]  ring tilt slope")
    for k in np.flatnonzero(ok):
        if k % 4 == 0 or k == worst or k == len(z) - 1:
            print(f"  {k:4d} {z[k]:8.2f} {leak[k]:+11.4f} {predicted[k]:+16.4f} {slopes[k]:+16.5f}")
    print(f"  max |leak| = {abs(leak[worst]):.4f} deg at strip {worst} (z = {z[worst]:.2f} m); bound {TOL_DEG} deg")
    assert ok.any(), "no strip ring defines a section"
    assert np.nanmax(np.abs(leak)) < TOL_DEG, (
        f"bending rotation about {axis_name} leaks {abs(leak[worst]):.4f} deg into the production section rotation "
        f"at strip {worst} (z = {z[worst]:.2f} m); bound {TOL_DEG} deg"
    )
