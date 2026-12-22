"""L5 T98 (logs/l5_twoway/t98/README.md section 4): the in-plane rigid-section constraint ``Tt K T`` of ``tools/l5tw_t98_core.py``.

Written BEFORE ``tools/l5tw_t98_core.py`` existed (RED first).  The references are closed forms or invariants, never the module's own output:

* a rigid in-plane motion of a ring (two translations and the rotation about the span axis, drilling rotation included) lies in the range of ``T`` and an ovalising field does not;
* the constraint is a pure elimination, so ``Tt K T`` of a symmetric ``K`` is symmetric and a rigid body motion of the WHOLE tube stays strain free (``K_B v = 0``, ``v . K_B v = 0``);
* a pinched ring (two equal and opposite radial forces, zero resultant) ovalises when free and does not move in its plane when constrained; the work of the same load can only fall
  (a constraint cannot soften a structure); a ring that is NOT a station keeps ovalising (the constraint is local);
* ``FactoredSolver`` (factor once, many right-hand sides) returns what the project's ``run_s5_oneway.solve_static`` returns.
"""

import sys
from pathlib import Path

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spla

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5tw_t98_core as C  # noqa: E402

DPN = 6


# ------------------------------------------------------------------------------------------------ geometry helpers
def tilted_ring(n_pts=24, radius=0.8, tilt_deg=4.0, skew=0.07, centre=(0.3, -0.2, 5.0)):
    """Nodes of an elliptic ring in the plane normal to a span axis tilted by ``tilt_deg`` about y; ``skew`` shifts the nodes along the axis (a seam-like helix of one turn)."""
    t = np.radians(tilt_deg)
    n = np.array([np.sin(t), 0.0, np.cos(t)])
    e1, e2, _ = C.section_basis(n)
    ang = 2.0 * np.pi * np.arange(n_pts) / n_pts
    pts = np.array(centre) + np.outer(radius * np.cos(ang), e1) + np.outer(0.6 * radius * np.sin(ang), e2) + np.outer(skew * ang / (2 * np.pi), n)
    return pts, n, ang


def full_dof_field(n_nodes, u, theta):
    out = np.zeros(DPN * n_nodes)
    out[0::DPN], out[1::DPN], out[2::DPN] = u[:, 0], u[:, 1], u[:, 2]
    out[3::DPN], out[4::DPN], out[5::DPN] = theta[:, 0], theta[:, 1], theta[:, 2]
    return out


def residual_in_range(T, active, u_full):
    """Relative least-squares residual of ``u_full`` against the columns of ``T`` (the constrained space)."""
    A = T[:, np.flatnonzero(active)].toarray()
    sol, *_ = np.linalg.lstsq(A, u_full, rcond=None)
    return float(np.linalg.norm(A @ sol - u_full) / max(np.linalg.norm(u_full), 1e-300))


# ------------------------------------------------------------------------------------------------ basis and claims
def test_section_basis_is_right_handed_orthonormal_and_normal_to_the_span():
    n = np.array([0.0697564737441253, 0.0, 0.9975640502598242])
    e1, e2, nn = C.section_basis(n)
    assert np.allclose(nn, n)
    assert abs(e1 @ n) < 1e-14 and abs(e2 @ n) < 1e-14 and abs(e1 @ e2) < 1e-14
    assert np.allclose(np.cross(e1, e2), n, atol=1e-14)
    assert np.isclose(np.linalg.norm(e1), 1.0) and np.isclose(np.linalg.norm(e2), 1.0)


def test_claim_nodes_gives_every_node_to_the_first_group_that_names_it_and_counts_the_conflicts():
    groups = [np.array([0, 1, 2, 3]), np.array([3, 4, 5]), np.array([5, 6, 7, 8])]
    out, n_conflicts = C.claim_nodes(groups)
    assert [list(g) for g in out] == [[0, 1, 2, 3], [4, 5], [6, 7, 8]]
    assert n_conflicts == 2


# ------------------------------------------------------------------------------------------------ the constraint space
def test_a_rigid_inplane_motion_with_free_warping_is_inside_the_constrained_space():
    pts, n, _ = tilted_ring()
    N = len(pts)
    T, active, info = C.build_transform(pts, [np.arange(N)], n, DPN * N, DPN)
    rng = np.random.default_rng(1)
    u, th = C.rigid_inplane_field(pts, pts.mean(0), a=0.013, b=-0.021, omega=0.004, span_dir=n)
    u = u + np.outer(rng.normal(size=N), n) * 0.01  # warping: any out-of-plane displacement is free
    e1, e2, _ = C.section_basis(n)
    r1, r2 = rng.normal(size=N), rng.normal(size=N)
    # rotations about the in-plane axes are free per node; their MEAN is the ring's rotation and enters the in-plane motion of a skewed ring through delta, so the test field has zero-mean ones
    th = th + np.outer(r1 - r1.mean(), e1) * 0.003 + np.outer(r2 - r2.mean(), e2) * 0.002
    assert residual_in_range(T, active, full_dof_field(N, u, th)) < 1e-12
    assert info["n_active_station_dofs"] == 3 and info["n_stations"] == 1


def test_an_ovalising_field_and_a_rotation_that_is_not_the_ring_rotation_are_outside_it():
    pts, n, ang = tilted_ring(skew=0.0)
    N = len(pts)
    T, active, _ = C.build_transform(pts, [np.arange(N)], n, DPN * N, DPN)
    e1, e2, _ = C.section_basis(n)
    c = pts.mean(0)
    r = pts - c
    rhat = r / np.linalg.norm(r, axis=1, keepdims=True)
    oval = 0.01 * np.cos(2.0 * ang)[:, None] * rhat  # radial cos(2 t): two opposite pairs move in, two out
    assert residual_in_range(T, active, full_dof_field(N, oval, np.zeros((N, 3)))) > 0.1
    u, th = C.rigid_inplane_field(pts, c, a=0.0, b=0.0, omega=0.004, span_dir=n)
    th_bad = th.copy()
    th_bad[3] += 0.5 * 0.004 * n  # the drilling rotation of one node disagrees with the ring rotation
    assert residual_in_range(T, active, full_dof_field(N, u, th_bad)) > 1e-3


def test_the_active_dimension_is_three_per_node_plus_three_per_station():
    pts, n, _ = tilted_ring(n_pts=20)
    N = len(pts)
    T, active, _ = C.build_transform(pts, [np.arange(N)], n, DPN * N, DPN)
    assert int(active.sum()) == 3 * N + 3
    assert np.linalg.matrix_rank(T[:, np.flatnonzero(active)].toarray()) == 3 * N + 3  # no redundant column


# ------------------------------------------------------------------------------------------------ the real shell assembler on a tube
@pytest.fixture(scope="module")
def tube():
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.material import IsotropicMaterial
    from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node
    from aeroelast.core.mesh.model import MeshModel
    from aeroelast.core.properties import ShellProperty
    from aeroelast.elements import ElementFamily

    n_circ, n_z, radius, length = 16, 6, 0.5, 3.0
    mesh = MeshModel()
    nodes = {}
    for j in range(n_z + 1):
        for i in range(n_circ):
            th = 2.0 * np.pi * i / n_circ
            nodes[i, j] = Node([radius * np.cos(th), radius * np.sin(th), length * j / n_z], geometric_node=False)
            mesh.add_node(nodes[i, j])
    for j in range(n_z):
        for i in range(n_circ):
            i2 = (i + 1) % n_circ
            mesh.add_element(MeshElement(nodes=[nodes[i, j], nodes[i2, j], nodes[i2, j + 1], nodes[i, j + 1]], element_type=ElementType.quad))
    mesh.add_element_set(ElementSet("tube", set(mesh.elements)))
    material = IsotropicMaterial(name="steel", E=2.0e11, nu=0.3, rho=7800.0)
    asm = MeshAssembler(mesh=mesh, model={"elements": {"span_direction": [0, 0, 1], "element_family": ElementFamily.SHELL, "properties": {"tube": ShellProperty(material, 0.01)}}})
    X = np.zeros((len(asm.nodes), 3))
    for nd in asm.nodes:
        X[asm.node_id_to_index[nd.id]] = nd.coords
    r, c, v = asm._rust.assemble_k()
    K = sp.coo_matrix((np.asarray(v), (np.asarray(r), np.asarray(c))), shape=(asm.dofs_count, asm.dofs_count)).tocsr()
    levels = np.round(X[:, 2] / (length / n_z)).astype(int)
    rings = [np.flatnonzero(levels == k) for k in range(n_z + 1)]
    return {"asm": asm, "X": X, "K": K, "rings": rings, "n_circ": n_circ, "n_z": n_z, "R": radius, "L": length}


def test_the_symmetry_of_K_survives_the_elimination_and_a_whole_tube_rigid_motion_stays_strain_free(tube):
    X, K, rings = tube["X"], tube["K"], tube["rings"]
    T, active, _ = C.build_transform(X, rings, np.array([0.0, 0.0, 1.0]), K.shape[0], DPN)
    KB = (T.T @ K @ T).tocsr()
    assert abs(KB - KB.T).max() <= 1e-12 * abs(KB).max()
    n_nodes = len(X)
    zero = np.zeros((n_nodes, 3))
    cases = {
        "x translation": (np.tile([1.0, 0.0, 0.0], (n_nodes, 1)), zero),
        "y translation": (np.tile([0.0, 1.0, 0.0], (n_nodes, 1)), zero),
        "rotation about the span axis": (np.cross(np.array([0.0, 0.0, 1.0]), X), np.tile([0.0, 0.0, 1.0], (n_nodes, 1))),
    }
    A = T[:, np.flatnonzero(active)]
    scale = abs(K).max()
    for name, (u, th) in cases.items():
        full = full_dof_field(n_nodes, u, th)
        v = spla.lsqr(A, full, atol=1e-14, btol=1e-14, iter_lim=5000)[0]
        vfull = np.zeros(K.shape[0])
        vfull[np.flatnonzero(active)] = v
        assert np.linalg.norm(T @ vfull - full) <= 1e-9 * np.linalg.norm(full), name  # the motion is representable
        assert np.linalg.norm(KB @ vfull) <= 1e-9 * scale * np.linalg.norm(vfull), name
        assert abs(vfull @ (KB @ vfull)) <= 1e-9 * scale * np.linalg.norm(vfull) ** 2, name


def _pinch_case(tube, station_levels):
    X, K, rings = tube["X"], tube["K"], tube["rings"]
    mid = tube["n_z"] // 2
    clamped = rings[0]
    free_mask = np.ones(K.shape[0], bool)
    for i in clamped:
        free_mask[DPN * i:DPN * i + DPN] = False
    f = np.zeros(K.shape[0])
    ring = rings[mid]
    ang = np.arctan2(X[ring, 1], X[ring, 0])
    a, b = ring[np.argmin(np.abs(ang))], ring[np.argmin(np.abs(np.abs(ang) - np.pi))]  # the two nodes on the x axis
    f[DPN * a + 0], f[DPN * b + 0] = -1.0e3, +1.0e3  # equal and opposite radial (x) forces: a pinch with zero resultant force and zero moment
    n_span = np.array([0.0, 0.0, 1.0])
    if station_levels:
        T, active, _ = C.build_transform(X, [rings[k] for k in station_levels], n_span, K.shape[0], DPN)
        KB, fB, free_B = C.reduce_system(K, f, T, active, free_mask)
        v = np.zeros(K.shape[0])
        v[free_B] = spla.spsolve(KB[free_B][:, free_B].tocsc(), fB[free_B])
        u = T @ v
    else:
        free = np.flatnonzero(free_mask)
        u = np.zeros(K.shape[0])
        u[free] = spla.spsolve(K[free][:, free].tocsc(), f[free])
    U = np.column_stack([u[0::DPN], u[1::DPN], u[2::DPN]])
    return U, float(0.5 * f @ u), ring


def test_a_pinched_ring_ovalises_free_and_does_not_move_in_its_plane_when_it_is_a_station(tube):
    mid = tube["n_z"] // 2
    X = tube["X"]
    n_span = np.array([0.0, 0.0, 1.0])
    U_free, W_free, ring = _pinch_case(tube, [])
    U_b, W_b, _ = _pinch_case(tube, [mid])
    d_free = C.ring_distortion_deg(X[ring], U_free[ring], n_span)
    d_b = C.ring_distortion_deg(X[ring], U_b[ring], n_span)
    assert d_free["rms_residual"] > 1e-8  # the free ring ovalises (premise of the test)
    assert d_b["rms_residual"] <= 1e-9 * d_free["rms_residual"]  # constrained: no ovalisation left
    assert np.abs(U_b[ring][:, :2]).max() <= 1e-9 * np.abs(U_free[ring][:, :2]).max()  # zero resultant force and moment: the rigid ring does not move in its plane
    assert W_b < W_free  # a constraint cannot soften a structure; here it stiffens
    assert W_b > 0.0


def test_the_constraint_is_local_a_ring_that_is_not_a_station_still_ovalises(tube):
    mid = tube["n_z"] // 2
    X = tube["X"]
    n_span = np.array([0.0, 0.0, 1.0])
    U_free, _, ring = _pinch_case(tube, [])
    U_nb, _, _ = _pinch_case(tube, [k for k in range(1, tube["n_z"] + 1) if k != mid])  # every other ring is a station
    d_free = C.ring_distortion_deg(X[ring], U_free[ring], n_span)
    d_nb = C.ring_distortion_deg(X[ring], U_nb[ring], n_span)
    assert d_nb["rms_residual"] > 1e-3 * d_free["rms_residual"]


def test_a_ring_with_a_clamped_node_is_refused(tube):
    X, K, rings = tube["X"], tube["K"], tube["rings"]
    free_mask = np.ones(K.shape[0], bool)
    for i in rings[0]:
        free_mask[DPN * i:DPN * i + DPN] = False
    T, active, _ = C.build_transform(X, [rings[0]], np.array([0.0, 0.0, 1.0]), K.shape[0], DPN)
    with pytest.raises(ValueError, match="clamped"):
        C.reduce_system(K, np.zeros(K.shape[0]), T, active, free_mask)


# ------------------------------------------------------------------------------------------------ the distortion read and the solver
def test_ring_distortion_of_a_rigid_motion_is_zero_and_its_rotation_is_returned_in_degrees():
    pts, n, _ = tilted_ring(skew=0.0)
    u, _ = C.rigid_inplane_field(pts, pts.mean(0), a=0.01, b=-0.02, omega=np.radians(1.0), span_dir=n)
    out = C.ring_distortion_deg(pts, u, n)
    assert out["rms_residual"] < 1e-14
    assert out["omega_deg"] == pytest.approx(1.0, abs=1e-10)
    assert out["deg"] < 1e-10


def test_ring_distortion_is_the_residual_rms_over_the_rms_radius_in_degrees():
    pts, n, ang = tilted_ring(skew=0.0, n_pts=40)
    c = pts.mean(0)
    r = pts - c
    rhat = r / np.linalg.norm(r, axis=1, keepdims=True)
    amp = 0.004
    oval = amp * np.cos(2.0 * ang)[:, None] * rhat
    out = C.ring_distortion_deg(pts, oval, n)
    rho = np.sqrt(np.mean(np.sum(r**2, axis=1)))
    # the cos(2 t) radial field is orthogonal to the rigid fit (translations and rotation): the residual is the field itself
    assert out["rms_residual"] == pytest.approx(np.sqrt(np.mean(np.sum(oval**2, axis=1))), rel=1e-6)
    assert out["deg"] == pytest.approx(np.degrees(out["rms_residual"] / rho), rel=1e-12)


def test_the_factored_solver_returns_what_solve_static_returns(tube):
    petsc4py = pytest.importorskip("petsc4py")  # noqa: F841
    import run_s5_oneway as R

    asm, K, rings = tube["asm"], tube["K"], tube["rings"]
    free = np.array(sorted(set(range(K.shape[0])) - {DPN * i + d for i in rings[0] for d in range(DPN)}), dtype=np.int64)
    rng = np.random.default_rng(3)
    solver = C.FactoredSolver(asm, K, free)
    for _ in range(2):  # the factorisation is reused: two right-hand sides
        f = np.zeros(K.shape[0])
        f[free] = rng.normal(size=len(free))
        ref = R.solve_static(asm, K, free, f)
        got = solver.solve(f)
        assert np.linalg.norm(got - ref) <= 1e-10 * np.linalg.norm(ref)


# ------------------------------------------------------------------------------------------------ skewed rings (added after job 11796173 showed the defect; written BEFORE the fix, RED first)
def test_a_skewed_ring_in_a_rigid_rotation_about_an_inplane_axis_is_inside_the_constrained_space():
    """The rings of the unstructured skin are helices of one turn (up to 0.6 m in z): the in-plane part of the displacement of a node at height ``delta`` above the station
    centroid includes ``Phi x delta n`` for the ring's rotation ``Phi`` about the in-plane axes.  Refusing it ties the ring to zero relative bending slope (README addendum 2)."""
    pts, n, _ = tilted_ring(skew=0.35)
    N = len(pts)
    T, active, _ = C.build_transform(pts, [np.arange(N)], n, DPN * N, DPN)
    e1, e2, _ = C.section_basis(n)
    c = pts.mean(0)
    for phi in (np.radians(0.8) * e1, np.radians(-0.5) * e2, np.radians(0.4) * e1 + np.radians(0.3) * e2):
        u = np.cross(phi, pts - c)  # rigid rotation of the whole ring about its centroid: the in-plane part is what the constraint must admit; the axial part is warping, free
        th = np.tile(phi, (N, 1))
        assert residual_in_range(T, active, full_dof_field(N, u, th)) < 1e-12


@pytest.fixture(scope="module")
def skewed_tube():
    """The steel tube of ``tube`` with every ring a helix of one turn (the node z shifts by ``i / n_circ`` of a row): the unstructured skin's seam, at the scale of the blade's rings."""
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.material import IsotropicMaterial
    from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node
    from aeroelast.core.mesh.model import MeshModel
    from aeroelast.core.properties import ShellProperty
    from aeroelast.elements import ElementFamily

    n_circ, n_z, radius, length = 16, 6, 0.5, 3.0
    h = length / n_z
    mesh = MeshModel()
    nodes = {}
    for j in range(n_z + 1):
        for i in range(n_circ):
            th = 2.0 * np.pi * i / n_circ
            nodes[i, j] = Node([radius * np.cos(th), radius * np.sin(th), (j + (i / n_circ if j < n_z else 0.0)) * h], geometric_node=False)
            mesh.add_node(nodes[i, j])
    for j in range(n_z):
        for i in range(n_circ):
            i2 = (i + 1) % n_circ
            mesh.add_element(MeshElement(nodes=[nodes[i, j], nodes[i2, j], nodes[i2, j + 1], nodes[i, j + 1]], element_type=ElementType.quad))
    mesh.add_element_set(ElementSet("tube", set(mesh.elements)))
    material = IsotropicMaterial(name="steel", E=2.0e11, nu=0.3, rho=7800.0)
    asm = MeshAssembler(mesh=mesh, model={"elements": {"span_direction": [0, 0, 1], "element_family": ElementFamily.SHELL, "properties": {"tube": ShellProperty(material, 0.01)}}})
    X = np.zeros((len(asm.nodes), 3))
    for nd in asm.nodes:
        X[asm.node_id_to_index[nd.id]] = nd.coords
    r, c, v = asm._rust.assemble_k()
    K = sp.coo_matrix((np.asarray(v), (np.asarray(r), np.asarray(c))), shape=(asm.dofs_count, asm.dofs_count)).tocsr()
    ids = np.zeros(len(X), dtype=int)
    for (_i, j), nd in nodes.items():
        ids[asm.node_id_to_index[nd.id]] = j
    rings = [np.flatnonzero(ids == k) for k in range(n_z + 1)]
    return {"asm": asm, "X": X, "K": K, "rings": rings, "n_z": n_z, "L": length}


def _tip_deflection(tube, station_levels):
    X, K, rings = tube["X"], tube["K"], tube["rings"]
    free_mask = np.ones(K.shape[0], bool)
    for i in rings[0]:
        free_mask[DPN * i:DPN * i + DPN] = False
    f = np.zeros(K.shape[0])
    tip = rings[-1]
    f[DPN * tip + 0] = 1.0e3 / len(tip)  # transverse load, resultant 1 kN
    if station_levels:
        T, active, _ = C.build_transform(X, [rings[k] for k in station_levels], np.array([0.0, 0.0, 1.0]), K.shape[0], DPN)
        KB, fB, free_B = C.reduce_system(K, f, T, active, free_mask)
        v = np.zeros(K.shape[0])
        v[free_B] = spla.spsolve(KB[free_B][:, free_B].tocsc(), fB[free_B])
        u = T @ v
    else:
        free = np.flatnonzero(free_mask)
        u = np.zeros(K.shape[0])
        u[free] = spla.spsolve(K[free][:, free].tocsc(), f[free])
    return float(u[0::DPN][tip].mean())


def test_rigid_sections_do_not_turn_a_cantilever_into_a_stiffer_beam_when_the_rings_are_skewed(skewed_tube):
    """A cantilever under a transverse tip load bends as a beam whatever the node numbering: rigid in-plane sections are the beam kinematics, so the tip deflection moves by a few
    percent at most (shear / load-introduction), never by tens of percent.  Reference: the free shell of the same tube; bound 15 %."""
    free = _tip_deflection(skewed_tube, [])
    all_rings = list(range(1, skewed_tube["n_z"] + 1))
    ratio = _tip_deflection(skewed_tube, all_rings) / free
    assert 0.85 <= ratio <= 1.0 + 1e-9
    every_other = _tip_deflection(skewed_tube, all_rings[1::2]) / free
    assert 0.85 <= every_other <= 1.0 + 1e-9


def test_ring_distortion_of_a_skewed_ring_in_a_rigid_body_rotation_about_an_inplane_axis_is_zero():
    """The distortion read must use the same rigid motion the constraint admits: the in-plane part of a rigid rotation of a helical ring is not distortion (README addendum 2)."""
    pts, n, _ = tilted_ring(skew=0.35, n_pts=40)
    e1, e2, _ = C.section_basis(n)
    c = pts.mean(0)
    phi = np.radians(0.6) * e1 - np.radians(0.4) * e2
    u = np.cross(phi, pts - c) + np.array([0.003, -0.002, 0.001]) + 0.002 * np.cross(n, pts - c)
    out = C.ring_distortion_deg(pts, u, n)
    assert out["rms_residual"] < 1e-12
    assert out["omega_deg"] == pytest.approx(np.degrees(0.002), abs=1e-9)
    assert out["phi1_deg"] == pytest.approx(0.6, abs=1e-9) and out["phi2_deg"] == pytest.approx(-0.4, abs=1e-9)
