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
from tools.corotational_shell import CorotationalShell, newton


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
