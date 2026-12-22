"""L5 T99 addendum 2 (logs/l5_twoway/t99/README_addendum2_opensg.md): OpenSG as the fourth arbiter.  The conversion of our mesh to an OpenSG SG yaml, the 6x6 permutation to the BeamDyn frame, and (only where
``opensg`` is importable) the verification cases V1-V4 with the SAME pre-set tolerances as b3_secfem.

Written BEFORE ``tools/l5tw_t99_opensg.py`` existed (RED first).  The pure part runs in the project environment; the solver part runs in ``$SCRATCH/envs/t99_opensg``
(``$SCRATCH/envs/t99_opensg/bin/python -I -m pytest tools/tests/test_l5tw_t99_opensg.py``).
"""

import sys
from pathlib import Path

import numpy as np
import pytest
import yaml

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5tw_t99_mesh as MS  # noqa: E402
import l5tw_t99_opensg as OS  # noqa: E402

YAML = TOOLS.parent / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"


def test_tri6_midside_nodes_and_shared_edges():
    nodes = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0]])
    tris = np.array([[0, 1, 2], [1, 3, 2]])
    n6, c6 = OS.tri3_to_tri6(nodes, tris)
    assert n6.shape == (4 + 5, 2) and c6.shape == (2, 6)  # five distinct edges
    assert np.allclose(n6[c6[0, 3]], [0.5, 0.0]) and np.allclose(n6[c6[0, 4]], [0.5, 0.5]) and np.allclose(n6[c6[0, 5]], [0.0, 0.5])  # gmsh tri6 order: 01, 12, 20
    assert c6[0, 4] == c6[1, 5]  # the shared edge (1, 2) is ONE node (edge 12 of the first, edge 20 of the second: 1 -> 3 -> 2 has the edge (2, 1) at index 5)
    assert np.array_equal(c6[:, :3], tris)


def test_yaml_text_has_the_opensg_layout():
    from shapely.geometry import box

    faces = [box(0.0, 0.0, 0.2, 0.1), box(0.2, 0.0, 0.5, 0.1)]
    specs = [MS.FaceSpec(mat=0, t=0.1, normal=(0.0, 1.0)), MS.FaceSpec(mat=1, t=0.1, normal=(1.0, 0.0))]
    m = MS.mesh_faces(faces, specs, MS.Level("t", ds_line=0.02, f=2.0, H=0.03), names=["gel", "carbon"])
    mats = {"gel": {"kind": "iso", "name": "gel", "E": 3.44e9, "nu": 0.3, "rho": 1235.0},
            "carbon": {"kind": "orth", "name": "carbon", "E1": 114.5e9, "E2": 8.39e9, "E3": 8.39e9, "G12": 5.99e9, "G13": 5.99e9, "G23": 5.99e9, "nu12": 0.27, "nu13": 0.27, "nu23": 0.27, "rho": 1220.0}}
    text = OS.opensg_yaml(m, mats, order=6)
    d = yaml.safe_load(text)
    assert d["msg"] == "solid" and d["n_model"] == 1 and d["refined"] == 1
    n6, c6 = OS.tri3_to_tri6(MS.to_secfem_xy(m.nodes), m.tris)
    assert len(d["nodes"]) == len(n6) and len(d["nodes"][0]) == 2
    assert len(d["elements"]) == len(m.tris) and len(d["elements"][0]) == 6 and min(min(r) for r in d["elements"]) == 1  # 1-based
    assert len(d["mat_id"]) == len(m.tris) and set(d["mat_id"]) == {1, 2}
    assert [x["name"] for x in d["materials"]] == ["gel", "carbon"]
    assert d["materials"][1]["E"] == [114.5e9, 8.39e9, 8.39e9] and d["materials"][1]["G"] == [5.99e9] * 3 and d["materials"][1]["nu"] == [0.27] * 3
    assert d["materials"][0]["E"] == [3.44e9] * 3 and d["materials"][0]["nu"] == [0.3] * 3 and d["materials"][0]["G"] == pytest.approx([3.44e9 / 2.6] * 3)
    fr = np.asarray(d["elementOrientations"], float).reshape(-1, 3, 3)
    assert len(fr) == len(m.tris)
    assert np.allclose(fr[:, 0], [0.0, 0.0, 1.0])  # e1 = the beam axis, components (y2, y3, axial)
    assert np.allclose(np.einsum("eij,eij->ei", fr, fr), 1.0) and np.allclose(np.einsum("ei,ei->e", fr[:, 1], fr[:, 2]), 0.0, atol=1e-12)
    assert np.allclose(np.cross(fr[:, 0], fr[:, 1]), fr[:, 2], atol=1e-12)  # right-handed
    # the wall normal of face 0 is +h: (c, h) = (0, 1) -> (x, y) = (-h, c) = (-1, 0), beta = 180 deg, e2 = the tangent (-sin beta, cos beta) = (0, -1), e3 = e1 x e2 = the INWARD normal (+1, 0)
    f0 = fr[m.mat == 0][0]
    assert np.allclose(f0[2], [1.0, 0.0, 0.0], atol=1e-12) and np.allclose(f0[1], [0.0, -1.0, 0.0], atol=1e-12)


def test_permutation_to_the_beamdyn_frame():
    K_bd = np.arange(36, dtype=float).reshape(6, 6)
    K_bd = K_bd + K_bd.T
    # OpenSG order [F1, F2, F3, M1, M2, M3] = [axial, shear x, shear y, torsion, bending Mx, bending My] ; BeamDyn [Fx, Fy, Fz, Mx, My, Mz]
    P = OS.OPENSG_TO_BEAMDYN
    assert list(P) == [1, 2, 0, 4, 5, 3]
    K_os = np.zeros((6, 6))
    for i in range(6):
        for j in range(6):
            K_os[P[i], P[j]] = K_bd[i, j]
    assert np.allclose(OS.to_beamdyn(K_os), K_bd)
    assert K_os[0, 4] == K_bd[2, 3]  # axial-bending coupling about the OpenSG x3 axis = the BeamDyn K[Fz, Mx]


# ------------------------------------------------------------------ the solver part (opensg environment only)
import l5tw_t99_verify as VF  # noqa: E402

try:
    import opensg  # noqa: F401

    HAS_OPENSG = True
except ImportError:
    HAS_OPENSG = False
needs_opensg = pytest.mark.skipif(not HAS_OPENSG, reason="opensg is not importable in this environment")


def check(rows: dict, tols: dict):
    bad = {q: (rows[q], tols[q]) for q in tols if not abs(rows[q][2]) <= tols[q]}
    assert not bad, f"outside the pre-set tolerance: {bad}"


@needs_opensg
def test_v1_isotropic_rectangle(tmp_path):
    check(VF.run_v1("m3", tmp_path, solver="opensg"), {"EA": 2e-3, "EI_edge": 5e-3, "EI_flap": 5e-3, "GJ": 1e-2, "ec_c": 2e-3, "ec_h": 2e-3, "c_sc": 2e-3, "h_sc": 2e-3})


@needs_opensg
def test_v2_thin_tube(tmp_path):
    check(VF.run_v2("m3", tmp_path, solver="opensg"), {"EA": 2e-3, "EI_edge": 5e-3, "EI_flap": 5e-3, "GJ": 1e-2, "c_sc": 2e-3, "h_sc": 2e-3})


@needs_opensg
@pytest.mark.parametrize("rot", [0.0, 90.0])
def test_v3_unequal_wall_box_in_both_orientations(tmp_path, rot):
    check(VF.run_v3("m3", tmp_path, rot_deg=rot, solver="opensg"), {"c_sc": 5e-3, "h_sc": 5e-3, "EA": 5e-3, "EI_edge": 1e-2, "EI_flap": 1e-2})


@needs_opensg
def test_v4_two_cell_composite_box_against_the_thin_wall_tool(tmp_path):
    check(VF.run_v4("m3", tmp_path, solver="opensg"), {"c_sc": 5e-3, "h_sc": 5e-3, "EA": 1e-2, "EI_edge": 1.5e-2, "EI_flap": 1.5e-2, "GJ": 3e-2})
