"""L5 T117 (S20; ``logs/l5_twoway/t117/DERIVATION.md``): the inertial gravity vector of a tilted shaft, ``tools/l5tw_t117_gravity.py``.

The function is pure.  The tests pin (a) the vector against the derivation (components, magnitude, the T32 vector at tilt 0 bit for bit), (b) the behaviour it must have once the
package rotates it into the blade frame (``CoordinateTransforms.to_rotating``, the Python twin of ``RotorTransforms::gravity_to_rotating``): a constant shaft component and an
in-plane component of constant magnitude turning once per revolution, (c) a closed-form beam check through the package's own static shell solve, and (d) that a sign mutant fails
every one of those checks.  No coupled run, no preCICE.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t117_gravity as T  # noqa: E402

G = 9.81
AXIS = [0.0, 1.0, 0.0]  # the L5 solid: rotation_axis, the rotor axis pointing DOWNWIND (src/aeroelast/core/mesh/cone.py:8-9)
UP = [0.0, 0.0, 1.0]  # the blade at theta = 0 (span_direction)
T32_VECTOR = np.array([0.0, 0.0, -9.81])  # cases of T32: gravity: [0.0, 0.0, -9.81]


def _rotating_vectors(vec, axis=AXIS, n=24):
    """``CoordinateTransforms.to_rotating`` of ``vec`` at ``n`` equispaced azimuths of a full revolution."""
    from aeroelast.solvers.fsi.corotational import CoordinateTransforms

    tr = CoordinateTransforms(rotation_axis=axis)
    thetas = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    return thetas, np.array([tr.to_rotating(np.asarray(vec, dtype=float), th) for th in thetas])


def violations(fn, tilt_deg=-6.0):
    """The physical properties the derivation requires of ``fn(tilt_deg, axis, blade_up) -> vector``; the list of those it breaks (empty = none).

    Used on the real function (must be empty) and on a sign mutant (must not be)."""
    out = []
    axis, up = np.array(AXIS), np.array(UP)
    g = np.asarray(fn(tilt_deg, AXIS, UP), dtype=float)
    if not math.isclose(float(np.linalg.norm(g)), G, rel_tol=1e-14):
        out.append("magnitude")
    shaft = float(g @ axis)
    # deck tilt -6 = nose up = the downwind shaft end points DOWN: gravity has a component along the downwind shaft, + g sin(6 deg)
    if not math.isclose(shaft, -G * math.sin(math.radians(tilt_deg)), rel_tol=1e-12, abs_tol=1e-15):
        out.append("shaft component = -g sin(tilt)")
    if not shaft > 0.0:
        out.append("nose-up tilt must push the blades downwind (shaft component > 0)")
    if abs(float(g @ np.cross(axis, up))) > 1e-14:
        out.append("lateral component must be zero")
    if not float(g @ up) < 0.0:
        out.append("blade-up component must point toward the root (negative)")
    thetas, rot = _rotating_vectors(g)
    if np.ptp(rot @ axis) > 1e-12:
        out.append("shaft component must be steady in the rotating frame")
    inplane = rot - np.outer(rot @ axis, axis)
    norms = np.linalg.norm(inplane, axis=1)
    if np.ptp(norms) > 1e-12 or not math.isclose(float(norms[0]), G * math.cos(math.radians(tilt_deg)), rel_tol=1e-12):
        out.append("in-plane component must have constant magnitude g cos(tilt)")
    # once per revolution: the first Fourier coefficient of the in-plane x component carries all of it, no other harmonic any
    spec = np.abs(np.fft.rfft(rot[:, 0]))
    if not (spec[1] > 0.0 and np.all(spec[2:] < 1e-9 * spec[1]) and spec[0] < 1e-9 * spec[1]):
        out.append("in-plane component must turn once per revolution")
    return out


def _mutant_sign(tilt_deg, rotation_axis, blade_up, g=G):
    """The classic error: the tilt applied with the wrong sense (the shaft component reversed)."""
    return T.tilted_gravity(-tilt_deg, rotation_axis, blade_up, g)


# ---------------------------------------------------------------------------------------------------------------
# the vector
# ---------------------------------------------------------------------------------------------------------------
def test_tilt_zero_is_the_t32_vector_bit_for_bit():
    v = T.tilted_gravity(0.0, AXIS, UP)
    assert v.dtype == np.float64 and v.shape == (3,)
    assert v.tobytes() == T32_VECTOR.tobytes()  # also no -0.0 anywhere


@pytest.mark.parametrize("tilt", [-6.0, -0.5, 0.0, 6.0, 30.0, -90.0])
def test_magnitude_is_preserved(tilt):
    assert math.isclose(float(np.linalg.norm(T.tilted_gravity(tilt, AXIS, UP))), G, rel_tol=1e-14)


def test_deck_tilt_minus_6_components():
    v = T.tilted_gravity(-6.0, AXIS, UP)
    s6, c6 = math.sin(math.radians(6.0)), math.cos(math.radians(6.0))
    np.testing.assert_allclose(v, [0.0, G * s6, -G * c6], rtol=1e-14, atol=0.0)
    assert v[1] == pytest.approx(1.02542, abs=5e-6)  # g sin 6 deg, downwind (+y)
    assert v[2] == pytest.approx(-9.75626, abs=5e-6)  # -g cos 6 deg, toward the root at theta = 0


@pytest.mark.parametrize("tilt", [-6.0, -3.0, 3.0, 12.5])
def test_shaft_component_is_minus_g_sin_tilt(tilt):
    v = T.tilted_gravity(tilt, AXIS, UP)
    assert float(v @ np.array(AXIS)) == pytest.approx(-G * math.sin(math.radians(tilt)), rel=1e-13)


def test_other_axes_and_unnormalised_inputs():
    # a different frame: axis +z, blade-up +x; lateral = axis x up = +y.  Inputs need not be unit vectors.
    v = T.tilted_gravity(-6.0, [0.0, 0.0, 5.0], [2.0, 0.0, 0.0])
    s6, c6 = math.sin(math.radians(6.0)), math.cos(math.radians(6.0))
    np.testing.assert_allclose(v, [-G * c6, 0.0, G * s6], rtol=1e-14, atol=1e-15)


@pytest.mark.parametrize(
    "axis, up, g",
    [([0, 0, 0], UP, G), (AXIS, [0, 0, 0], G), ([0, 1, 0], [0, 1, 1], G), ([0, 1, 0], [0, 1, 0], G), (AXIS, UP, float("nan")), (AXIS, UP, -9.81), ([0, 1], UP, G)],
)
def test_degenerate_inputs_are_refused(axis, up, g):
    with pytest.raises(ValueError):
        T.tilted_gravity(-6.0, axis, up, g)


def test_non_finite_tilt_is_refused():
    with pytest.raises(ValueError):
        T.tilted_gravity(float("inf"), AXIS, UP)


def test_cli_prints_the_case_yaml_line(capsys):
    assert T.main(["--tilt-deg", "-6"]) == 0
    line = capsys.readouterr().out.strip().splitlines()[-1]
    assert line.startswith("gravity: [0.0, 1.02")
    vals = [float(x) for x in line[line.index("[") + 1 : line.index("]")].split(",")]
    np.testing.assert_allclose(vals, T.tilted_gravity(-6.0, AXIS, UP), rtol=0, atol=0)  # the printed text round-trips exactly (repr)


# ---------------------------------------------------------------------------------------------------------------
# through the package's rotating-frame transform, and the sign mutant
# ---------------------------------------------------------------------------------------------------------------
def test_rotating_frame_has_steady_shaft_component_and_1p_inplane_component():
    assert violations(T.tilted_gravity) == []
    thetas, rot = _rotating_vectors(T.tilted_gravity(-6.0, AXIS, UP))
    s6, c6 = math.sin(math.radians(6.0)), math.cos(math.radians(6.0))
    np.testing.assert_allclose(rot[:, 1], G * s6, rtol=1e-13)  # steady, downwind
    np.testing.assert_allclose(rot[:, 0], G * c6 * np.sin(thetas), atol=1e-12)  # 1P, + x (leading edge) at 90 deg
    np.testing.assert_allclose(rot[:, 2], -G * c6 * np.cos(thetas), atol=1e-12)  # toward the root at 0, away at 180
    # T32's untilted vector rotates the same way, with no shaft component: the tilted vector is a pure addition of the steady part
    _, rot0 = _rotating_vectors(T32_VECTOR)
    assert np.ptp(rot0[:, 1]) == 0.0 and rot0[0, 1] == 0.0


def test_sign_mutant_fails_the_physical_checks():
    assert violations(_mutant_sign) != []
    assert any("shaft component" in v or "downwind" in v for v in violations(_mutant_sign))
    # and the mutant is the right size: only the shaft component changed sign, so a magnitude-only test would not catch it
    m = _mutant_sign(-6.0, AXIS, UP)
    r = T.tilted_gravity(-6.0, AXIS, UP)
    assert math.isclose(float(np.linalg.norm(m)), float(np.linalg.norm(r)), rel_tol=1e-14)
    assert m[1] == pytest.approx(-r[1], rel=1e-14) and m[2] == pytest.approx(r[2], rel=1e-14)


# ---------------------------------------------------------------------------------------------------------------
# closed-form physics: a clamped strip, loaded by the node masses times the rotated vector, through the package's own static shell solve
# ---------------------------------------------------------------------------------------------------------------
L_STRIP, B_STRIP, H_STRIP = 1.0, 0.1, 0.001  # span (+z), width (+x), thickness (+y = the flap normal); steel, nu 0 so the beam formula is exact
E_STEEL, RHO_STEEL = 2.1e11, 7800.0
NX, NZ = 2, 16
TIP_REL_ERR = 1e-4  # measured 1e-6 (logs/l5_twoway/t117/strip_measured.out): nu 0 and a uniform load, the 16 x 2 mesh reproduces the beam; 1e-4 still fails a wrong factor (cos for sin: 9.5x)


def _strip_tip_displacement(gravity_global, theta=0.0):
    """Tip (x, y) displacement of the clamped strip under ``m_i * R^T(theta) g`` per node (node masses from the mass matrix row sums, as ``rotor.py:1986``)."""
    from aeroelast.core.bc import DirichletCondition, NodalLoad
    from aeroelast.core.material import IsotropicMaterial
    from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node, NodeSet
    from aeroelast.core.mesh.model import MeshModel
    from aeroelast.core.properties import ShellProperty
    from aeroelast.elements import ElementFamily
    from aeroelast.solvers.elasticity.static_linear import StaticLinearSolver
    from aeroelast.solvers.fsi.corotational import CoordinateTransforms
    from aeroelast.solvers.fsi.rotor import _per_node_translational_masses

    Node._id_counter = 0
    MeshElement._id_counter = 0
    mesh = MeshModel()
    grid = {}
    for k, z in enumerate(np.linspace(0.0, L_STRIP, NZ + 1)):
        for i, x in enumerate(np.linspace(0.0, B_STRIP, NX + 1)):
            node = Node([float(x), 0.0, float(z)], geometric_node=False)
            mesh.add_node(node)
            grid[(i, k)] = node
    for k in range(NZ):
        for i in range(NX):
            mesh.add_element(MeshElement(nodes=[grid[(i, k)], grid[(i + 1, k)], grid[(i + 1, k + 1)], grid[(i, k + 1)]], element_type=ElementType.quad))
    mesh.add_node_set(NodeSet("clamped", {n for n in mesh.nodes if abs(n.z) < 1e-12}))
    mesh.add_element_set(ElementSet("plate", set(mesh.elements)))
    cfg = {"solver": {}, "elements": {"element_family": ElementFamily.SHELL, "properties": {"plate": ShellProperty(material=IsotropicMaterial(name="steel", E=E_STEEL, nu=0.0, rho=RHO_STEEL), thickness=H_STRIP)}, "span_direction": (0.0, 0.0, 1.0)}}
    solver = StaticLinearSolver(mesh, cfg)
    dpn = solver.domain.dofs_per_node
    idx = mesh.node_id_to_index
    clamped = sorted({idx[n.id] * dpn + d for n in mesh.get_node_set("clamped").nodes.values() for d in range(dpn)})
    solver.add_dirichlet_conditions([DirichletCondition(clamped, 0.0)])
    mr, _mc, mv = solver.domain._rust.assemble_m()
    n_nodes = len(solver.domain.nodes)
    masses = _per_node_translational_masses(np.asarray(mr), np.asarray(mv), dpn, n_nodes, n_nodes * dpn)
    assert masses.sum() == pytest.approx(RHO_STEEL * L_STRIP * B_STRIP * H_STRIP, rel=1e-12)  # the node masses carry the strip's mass
    g_rot = CoordinateTransforms(rotation_axis=AXIS).to_rotating(np.asarray(gravity_global, dtype=float), theta)
    loads = []
    for node in solver.domain.nodes:
        i0 = idx[node.id] * dpn
        loads.append(NodalLoad([i0, i0 + 1, i0 + 2], (masses[idx[node.id]] * g_rot).tolist()))
    solver.add_nodal_loads(loads)
    u = solver.solve()
    tip = [n for n in mesh.nodes if abs(n.z - L_STRIP) < 1e-12]
    return tuple(float(np.mean([u[idx[n.id] * dpn + d] for n in tip])) for d in (0, 1))


def _beam_tip(g_along_y):
    """Euler-Bernoulli cantilever under the self-weight per length rho b h g: w = q L^4 / (8 E I), I = b h^3 / 12."""
    return RHO_STEEL * B_STRIP * H_STRIP * g_along_y * L_STRIP**4 / (8.0 * E_STEEL * B_STRIP * H_STRIP**3 / 12.0)


def test_steady_shaft_component_bends_the_strip_downwind_by_the_beam_formula():
    g_in = T.tilted_gravity(-6.0, AXIS, UP)
    ux, uy = _strip_tip_displacement(g_in, theta=0.0)
    expected = _beam_tip(G * math.sin(math.radians(6.0)))
    assert uy > 0.0  # downwind (+y): the nose-up rotor's blades lean downwind under their own weight
    assert uy == pytest.approx(expected, rel=TIP_REL_ERR)
    assert abs(ux) < 1e-9 * abs(uy)  # at theta = 0 the in-plane component is along the span: no lateral bending
    # the mutant (tilt applied the other way) bends it the other way by the same amount
    _, uy_m = _strip_tip_displacement(_mutant_sign(-6.0, AXIS, UP), theta=0.0)
    assert uy_m < 0.0 and uy_m == pytest.approx(-uy, rel=1e-9)
    # tilt 0 (T32): no flap displacement from gravity at any azimuth
    _, uy0 = _strip_tip_displacement(T32_VECTOR, theta=0.0)
    assert abs(uy0) < 1e-9 * abs(uy)


def test_flap_deflection_is_steady_and_the_edge_deflection_turns_once_per_revolution():
    g_in = T.tilted_gravity(-6.0, AXIS, UP)
    thetas = [0.0, 0.5 * math.pi, math.pi, 1.5 * math.pi]
    tips = [_strip_tip_displacement(g_in, th) for th in thetas]
    uys = [t[1] for t in tips]
    assert max(uys) - min(uys) < 1e-9 * abs(uys[0])  # steady in the rotating frame
    uxs = [t[0] for t in tips]
    assert abs(uxs[0]) < 1e-12 and abs(uxs[2]) < 1e-12
    assert uxs[1] > 0.0 > uxs[3] and uxs[1] == pytest.approx(-uxs[3], rel=1e-9)  # in-plane component: +x at 90 deg, -x at 270 deg
