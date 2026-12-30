"""The corotational shell tool: rigid motion, tangent, energy, and published / CalculiX large rotation cases."""
import math

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.spatial.transform import Rotation

from aeroelast.core.assembler import MeshAssembler
from aeroelast.core.material import IsotropicMaterial
from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement
from aeroelast.core.properties import ShellProperty
from aeroelast.elements import ElementFamily
from tests.conftest import ccx_bin_or_skip
from tests.support.strip_cantilever import ELASTICA, STEEL, build_cantilever_mesh
from tests.validation.benchmarks import test_twisted_beam_nlgeom_calculix as TB
from tools.corotational_shell import CorotationalShell, newton, settle


def model(length, width, nx, ny, material, thickness, twist=0.0, triangles=False):
    mesh = build_cantilever_mesh(L=length, b=width, nx=nx, ny=ny)
    if twist:
        for n in mesh.nodes:
            p, y = twist * n.x / length, n.y - width / 2
            n.coords[1], n.coords[2] = float(y * math.cos(p)), float(y * math.sin(p))
    mesh = split(mesh) if triangles else mesh
    asm = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (1.0, 0.0, 0.0), "properties": {"plate": ShellProperty(material=material, thickness=thickness)}}})
    X = np.array([n.coords for n in mesh.nodes], float)
    return CorotationalShell(asm, X), X


def split(mesh):
    """The same surface with every quadrilateral cut into two triangles."""
    out = type(mesh)()
    for n in mesh.nodes:
        out.add_node(n)
    for e in list(mesh.elements):
        q = list(e.nodes)
        for s in ((0, 1, 2), (0, 2, 3)):
            out.add_element(MeshElement(nodes=[q[i] for i in s], element_type=ElementType.triangle))
    out.add_element_set(ElementSet("plate", set(out.elements)))
    return out


def twisted(nx=24, ny=4, triangles=False):
    return model(TB.LENGTH, TB.WIDTH, nx, ny, IsotropicMaterial(name="Simo", E=TB.YOUNG, nu=TB.POISSON, rho=1.0), TB.THICKNESS, TB.TWIST, triangles)


def solve(shell, X, load, steps):
    free = np.setdiff1d(np.arange(shell.n), (np.flatnonzero(X[:, 0] < 1e-9)[:, None] * 6 + np.arange(6)).ravel())

    def step(K, r):
        A = sp.coo_matrix((K[2], (K[0], K[1])), shape=(shell.n,) * 2).tocsc()[free][:, free]
        du = np.zeros(shell.n)
        du[free] = sla.spsolve(A, r[free])
        return du

    state, its = shell.rest(), []
    for lam in np.linspace(0, 1, steps + 1)[1:]:
        state, h = newton(shell, state, lam * load, step, free, np.linalg.norm(load), tol=1e-6)  # round-off floor about 1e-7 on the thinnest strip
        assert h[-1] <= 1e-6, h
        its.append(len(h))
    return state[0] - X, its


@pytest.mark.parametrize("axis", [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 2, -1)])
@pytest.mark.parametrize("angle", [0.05, 0.5, 2.5])
@pytest.mark.parametrize("triangles", [False, True])
def test_a_rigid_motion_of_a_curved_shell_gives_no_force(axis, angle, triangles):
    shell, X = twisted(triangles=triangles)
    R = Rotation.from_rotvec(angle * np.array(axis) / np.linalg.norm(axis)).as_matrix()
    f = shell.evaluate((X @ R.T + [1.0, -2.0, 3.0], np.tile(R, (len(X), 1, 1))))
    stretch = shell.evaluate((X * 1.001, shell.rest()[1]))
    assert np.linalg.norm(f) < 1e-8 * np.linalg.norm(stretch)


def test_force_is_the_gradient_of_the_energy_and_the_tangent_its_derivative():
    shell, X = twisted(12, 3)
    rng = np.random.default_rng(1)
    big, small = np.zeros((len(X), 6)), 1e-3 * rng.standard_normal((len(X), 6))
    big[:, 1], big[:, 5] = 0.02 * X[:, 0] ** 2, 0.04 * X[:, 0]
    state = shell.move(shell.move(shell.rest(), big.ravel()), small.ravel())
    f, (r, c, v) = shell.evaluate(state, tangent=True)
    d = rng.standard_normal(shell.n)
    e = 1e-6
    fp = shell.evaluate(shell.move(state, e * d))
    ep = shell.energy
    fm = shell.evaluate(shell.move(state, -e * d))
    assert (ep - shell.energy) / (2 * e) == pytest.approx(f @ d, rel=1e-6)
    Kd = sp.coo_matrix((v, (r, c)), shape=(shell.n,) * 2).tocsr() @ d
    assert np.linalg.norm((fp - fm) / (2 * e) - Kd) < 1e-2 * np.linalg.norm(Kd)  # terms of second order in the local strain are left out


@pytest.mark.parametrize("alpha", [1.0, 2.0])
def test_elastica(alpha):
    shell, X = model(1.0, 0.1, 32, 2, STEEL.__class__(name="s", E=STEEL.E, nu=0.0, rho=1.0), 0.001)
    load, tip = np.zeros(shell.n), np.flatnonzero(X[:, 0] > 1 - 1e-9)
    load[tip * 6 + 2] = alpha * 2.1e11 * 0.1 * 0.001**3 / 12 / len(tip)
    u, _ = solve(shell, X, load, 8)
    w, a = ELASTICA[alpha]
    print("elastica", alpha, u[tip[1]].round(5), (w, a))
    assert u[tip[1], 2] == pytest.approx(w, rel=0.005) and u[tip[1], 0] == pytest.approx(a, rel=0.005)


@pytest.mark.parametrize("case,load,nl,nw,tol", [("in-plane", 10.0, 48, 8, 0.01), ("out-of-plane", 5.0, 48, 8, 0.015)])
def test_twisted_beam_matches_calculix(tmp_path, case, load, nl, nw, tol):
    ccx = TB._ccx_tip(tmp_path, ccx_bin_or_skip(), case, load, nl, nw)
    shell, X = twisted(nl, nw)
    tip = int(np.argmin(np.linalg.norm(X - [TB.LENGTH, 0, 0], axis=1)))
    f = np.zeros(shell.n)
    f[6 * tip + TB.LOAD_DOF[case]] = load
    u, its = solve(shell, X, f, 8)
    err = np.linalg.norm(u[tip] - ccx) / np.linalg.norm(ccx)
    print(case, "ours", u[tip].round(4), "ccx", np.round(ccx, 4), "error %.4f" % err, "iterations", its)
    assert err < tol


def test_the_viscosity_is_consistent_and_silent_under_rigid_motion():
    shell, X = twisted(8, 2)
    rng = np.random.default_rng(3)
    a = shell.move(shell.rest(), 1e-2 * rng.standard_normal(shell.n))
    plain = shell.evaluate(a)
    shell.hold(a, 0.7)
    assert np.allclose(shell.evaluate(a), plain, rtol=1e-12)
    R = Rotation.from_rotvec([0.4, -0.9, 0.3]).as_matrix()
    assert np.linalg.norm(shell.evaluate((a[0] @ R.T, R @ a[1])) - (plain.reshape(-1, 3) @ R.T).ravel()) < 1e-8 * np.linalg.norm(plain)
    b, v = shell.move(a, 1e-2 * rng.standard_normal(shell.n)), rng.standard_normal(shell.n)
    _, (r, c, k) = shell.evaluate(b, tangent=True)
    num = (shell.evaluate(shell.move(b, 1e-6 * v)) - shell.evaluate(shell.move(b, -1e-6 * v))) / 2e-6
    assert np.linalg.norm(num - np.bincount(r, k * v[c], shell.n)) < 1e-6 * np.linalg.norm(num)


@pytest.mark.parametrize("start", ["small", "far"])
def test_buckled_plate_reached_through_the_viscosity(start):
    """Square plate, simply supported, unloaded edges held in their plane, end shortening 1.5 times the critical one; amplitude of the one-term von Karman solution."""
    a, h, E, nu = 1.0, 0.01, 70e9, 0.3
    shell, X = model(a, a, 16, 16, IsotropicMaterial(name="Al", E=E, nu=nu, rho=2700.0), h)
    q = 4 * np.pi**2 * E * h**2 / (12 * (1 - nu**2) * a**2)
    e = 1.5 * q * (1 - nu) / E
    amp = np.sqrt((E * e / (1 - nu) - q) / (E * (1 + 2 / (1 - nu))) * 8 * a**2 / np.pi**2)
    y = X[:, 1] - X[:, 1].min()
    ex, ey = (X[:, 0] < 1e-9) | (X[:, 0] > a - 1e-9), (y < 1e-9) | (y > a - 1e-9)
    fixed = np.r_[6 * np.flatnonzero(ex), 6 * np.flatnonzero(ey) + 1, 6 * np.flatnonzero(ex | ey) + 2, 6 * np.flatnonzero(ex | ey) + 5]  # the last: a flat regular mesh has a free alternating drilling pattern
    free = np.setdiff1d(np.arange(shell.n), fixed)

    def step(K, r):
        A = sp.coo_matrix((K[2], (K[0], K[1])), shape=(shell.n,) * 2).tocsc()[free][:, free]
        du = np.zeros(shell.n)
        du[free] = sla.spsolve(A, r[free])
        return du

    def negatives(K):
        A = sp.coo_matrix((K[2], (K[0], K[1])), shape=(shell.n,) * 2).tocsc()[free][:, free]
        lu = sla.splu((0.5 * (A + A.T)).tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
        return int((lu.U.diagonal() < 0).sum())

    x, Ra = shell.rest()
    x[:, 0] -= e * X[:, 0]
    shape = np.sin(np.pi * X[:, 0] / a) * np.sin(np.pi * y / a)
    x[:, 2] += (0.02 if start == "small" else -0.3) * amp * shape
    state, hist = settle(shell, (x, Ra), np.zeros(shell.n), step, negatives, free, E * h * e * a, eta=1.0, tol=1e-8)
    assert hist is not None and hist[-1] <= 1e-8
    w = state[0][:, 2]
    print(np.abs(w).max() / amp)
    assert abs(np.abs(w).max() / amp - 1) < 0.03, np.abs(w).max() / amp
    _, K = shell.evaluate(state, tangent=True)
    A = sp.coo_matrix((K[2], (K[0], K[1])), shape=(shell.n,) * 2).tocsc()[free][:, free]
    assert sla.eigsh(0.5 * (A + A.T), k=1, sigma=0, return_eigenvectors=False)[0] > 0
