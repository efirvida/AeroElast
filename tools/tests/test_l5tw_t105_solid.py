"""L5 T105 (README section 3, M2; addendum 1 section 3): ``tools/l5tw_t105_solid.py``, the CalculiX arbiter.  Written BEFORE the module existed (RED first).

* mesh: the lattice generator on a plain bar and on the box; conforming (no duplicate node coordinates, every node used), all trilinear corner volumes positive, total volume
  against the analytic one (bar; box twin ``A0 L`` with ``A0`` the area of the mid-line-centred annulus; taper ``A0 int s^2 dz``), >= 2 elements through every wall;
* deck + reader: a prismatic square bar under a tip force and tip moments through ``*RIGID BODY`` against Euler-Bernoulli (+ Timoshenko shear for the force) and Saint-Venant
  torsion (3 % / 6 %): this fixes the convention of the reference node and the rotation node (moments on its dofs 1 - 3 are moments about the reference node).
"""

import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5tw_t105_core as C  # noqa: E402
import l5tw_t105_solid as S  # noqa: E402

CCX = "/scratch/leahk/eduardo.donestevez/venv/bin/ccx"


def hex_volumes(nodes, elems):
    """Signed volume of every hexahedron from its eight corners by the 2x2x2 Gauss rule of the trilinear map."""
    g = np.array([-1.0, 1.0]) / np.sqrt(3.0)
    corner = np.array([(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1), (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1)], float)
    vols = np.zeros(len(elems))
    for e, el in enumerate(elems):
        P = nodes[el[:8]]
        for a in g:
            for b in g:
                for c in g:
                    dN = 0.125 * np.column_stack([corner[:, 0] * (1 + corner[:, 1] * b) * (1 + corner[:, 2] * c), corner[:, 1] * (1 + corner[:, 0] * a) * (1 + corner[:, 2] * c),
                                                  corner[:, 2] * (1 + corner[:, 0] * a) * (1 + corner[:, 1] * b)])
                    vols[e] += np.linalg.det(dN.T @ P)
    return vols


def test_bar_lattice_mesh_is_conforming_and_has_the_right_volume():
    m = S.lattice_mesh(np.linspace(-0.1, 0.1, 5), np.linspace(-0.1, 0.1, 5), np.linspace(0.0, 2.0, 9), keep=np.ones((4, 4), bool), scale=lambda z: 1.0)
    assert m["elems"].shape == (4 * 4 * 8, 20)
    assert len(np.unique(np.round(m["nodes"], 12), axis=0)) == len(m["nodes"])
    assert np.unique(m["elems"]).size == len(m["nodes"])
    v = hex_volumes(m["nodes"], m["elems"])
    assert v.min() > 0 and v.sum() == pytest.approx(0.2 * 0.2 * 2.0, rel=1e-12)


@pytest.mark.parametrize("tapered", [False, True])
def test_box_volume_and_conformity(tapered):
    m = S.build("A", tapered)
    b, a = C.B_MID, C.A_MID
    area = (b + (C.T_LE + C.T_TE) / 2) * (a + C.T_FL) - (b - (C.T_LE + C.T_TE) / 2) * (a - C.T_FL)
    z = np.linspace(0, C.LENGTH, 20001)
    ref = area * np.trapezoid(C.scale(z, tapered) ** 2, z)
    v = hex_volumes(m["nodes"], m["elems"])
    assert v.min() > 0 and v.sum() == pytest.approx(ref, rel=1e-9)
    assert len(np.unique(np.round(m["nodes"], 10), axis=0)) == len(m["nodes"])
    assert np.unique(m["elems"]).size == len(m["nodes"])
    n_le, n_te, n_fl = C.LEVELS["A"]["solid"]
    assert min(n_le, n_te, n_fl) >= 2
    assert m["nodes"][m["root"]][:, 2].max() == 0.0 and np.allclose(m["nodes"][m["tip"]][:, 2], C.LENGTH)


@pytest.mark.skipif(not shutil.which(CCX) and not Path(CCX).exists(), reason="ccx not available")
def test_ccx_rigid_tip_bar_against_beam_theory(tmp_path):
    a, L, Em, nu = 0.2, 2.0, 70.0e9, 0.3
    G = Em / (2 * (1 + nu))
    m = S.lattice_mesh(np.linspace(-a / 2, a / 2, 5), np.linspace(-a / 2, a / 2, 5), np.linspace(0.0, L, 17), keep=np.ones((4, 4), bool), scale=lambda z: 1.0)
    cases = {"Fy": ((0.0, 1.0e3, 0.0), (0.0, 0.0, 0.0)), "Mx": ((0.0, 0.0, 0.0), (1.0e3, 0.0, 0.0)), "Mz": ((0.0, 0.0, 0.0), (0.0, 0.0, 1.0e3))}
    inp = S.write_inp(tmp_path / "bar.inp", m, cases, ref_xyz=(0.0, 0.0, L), E=Em, nu=nu)
    S.run_ccx(inp, threads=2)
    U = S.read_frd(inp.with_suffix(".frd"), len(cases))
    tip, X = m["tip"], m["nodes"]
    I = a**4 / 12.0
    # Fy: tip deflection (bending + shear) and tip rotation theta_x = d u_z / d y
    uy = U[0][tip + 1, 1].mean()
    assert uy == pytest.approx(1.0e3 * L**3 / (3 * Em * I) + 1.0e3 * L / ((5.0 / 6.0) * G * a * a), rel=0.03)
    th = np.polyfit(X[tip, 1], U[0][tip + 1, 2], 1)[0]
    assert th == pytest.approx(-1.0e3 * L**2 / (2 * Em * I), rel=0.03)  # a +y force at the tip is the moment z_hat x y_hat = -x_hat per unit lever
    # Mx: pure bending, theta_x = M L / (E I)
    th = np.polyfit(X[tip, 1], U[1][tip + 1, 2], 1)[0]
    assert th == pytest.approx(1.0e3 * L / (Em * I), rel=0.03)
    # Mz: Saint-Venant torsion of the square bar, J = 0.1406 a^4
    w = C.planar_twist(X[tip], U[2][tip + 1])
    assert w == pytest.approx(1.0e3 * L / (G * 0.1406 * a**4), rel=0.06)
