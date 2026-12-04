"""Ply stress recovery must use the same fibre axis as the stiffness when ``span_direction`` is set.

With ``span_direction`` the assembler rotates every ply by a per-element offset so that the laminate 1-axis is the
span, whatever the element's first edge is (``crates/aeroelast-py/src/assembler.rs``, ``p.angle + angle_deg``).  The
stress recovery builds ``Qbar`` from the stored ply angle (``stress_recovery.py``, ``_composite_ply_groups``) and
multiplies the element-local strain.  This test loads a UD 0 deg strip along its fibres on two meshes that differ
only in the element connectivity start node:

* ``edge_span``:  edge 0->1 along the span (offset 0);
* ``edge_chord``: edge 0->1 across the span (offset 90 deg), the orientation of 97 % of the area of the IEA-15 gmsh
  N20 mesh (measured 2026-12-04, ``logs/check/edge_orient.log``);
* ``tri_span`` / ``tri_chord``: the same two start nodes with every quad split into two triangles (MITC3 keeps its
  own material reference, so its offset is a separate code path).

The ``*_30`` cases turn ``span_direction`` 30 deg away from the load in the plate plane, so the rotation to the
laminate axes is exercised with a non-trivial angle (its shear terms vanish at 0 and 90 deg).

Metric, reference, tolerance
----------------------------
* tip displacement ``u = F L / (E1 B H)`` (uniaxial bar, fibres along the load; the 0 deg cases only), 1 %: checks
  that the STIFFNESS follows ``span_direction`` whatever the first edge is;
* ply stress components at the centre element, reported in the LAMINATE axes (x = projected span, y = normal x span):
  the uniaxial state ``sigma = F / (B H)`` along the strip seen from axes at ``phi``,
  ``(sigma cos^2, sigma sin^2, -sigma sin cos)`` -- statics, independent of the material; each component within
  ``TOL_CLT`` = 5 % of ``sigma`` (the bound of ``test_composite_ply_stress_parity.py``);
* largest principal ply stress ``sigma_1 = sigma``, same bound (frame independent).
"""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("petsc4py", reason="PETSc not available")
pytest.importorskip("_aeroelast", reason="Rust backend not available")

from tests import _production_arbiter as arbiter  # noqa: E402
from aeroelast.core.assembler import MeshAssembler  # noqa: E402
from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node, NodeSet  # noqa: E402
from aeroelast.core.mesh.model import MeshModel  # noqa: E402
from aeroelast.elements import ElementFamily  # noqa: E402
from aeroelast.models.blade.model import build_rust_properties  # noqa: E402
from aeroelast.postprocess.stress_recovery import StressLocation, StressRecovery, StressType  # noqa: E402

L, B, H = 1.0, 0.1, 0.005
NX, NY = 8, 2
FORCE = 1000.0
E1, E2, G12, G23, NU12, RHO = 120e9, 10e9, 5e9, 3e9, 0.3, 1000.0
SIGMA_REF = FORCE / (B * H)  # 2 MPa along the fibres
U_REF = FORCE * L / (E1 * B * H)
TOL_U = 0.01
TOL_CLT = 0.05
#: name -> (start-node shift, triangles, angle of span_direction from the strip axis [deg])
SHIFT = {"edge_span": (0, False, 0.0), "edge_chord": (1, False, 0.0), "tri_span": (0, True, 0.0), "tri_chord": (1, True, 0.0),
         "edge_span_30": (0, False, 30.0), "edge_chord_30": (1, False, 30.0), "tri_chord_30": (1, True, 30.0)}
ON_AXIS = [name for name, case in SHIFT.items() if case[2] == 0.0]


def _mesh(shift: int, triangles: bool) -> MeshModel:
    """Strip along x (clamped at x = 0); ``shift`` rotates the element's start node, the geometry is unchanged."""
    Node._id_counter = 0
    MeshElement._id_counter = 0
    mesh = MeshModel()
    grid = {}
    for j, y in enumerate(np.linspace(0.0, B, NY + 1)):
        for i, x in enumerate(np.linspace(0.0, L, NX + 1)):
            grid[(i, j)] = Node([float(x), float(y), 0.0], geometric_node=False)
            mesh.add_node(grid[(i, j)])
    for j in range(NY):
        for i in range(NX):
            quad = [grid[(i, j)], grid[(i + 1, j)], grid[(i + 1, j + 1)], grid[(i, j + 1)]]
            quad = quad[shift:] + quad[:shift]
            if triangles:
                for tri in (quad[:3], [quad[2], quad[3], quad[0]]):
                    mesh.add_element(MeshElement(nodes=tri, element_type=ElementType.triangle))
            else:
                mesh.add_element(MeshElement(nodes=quad, element_type=ElementType.quad))
    mesh.add_node_set(NodeSet("clamped", {n for n in mesh.nodes if np.isclose(n.x, 0.0, atol=1e-12)}))
    mesh.add_element_set(ElementSet("plate", set(mesh.elements)))
    return mesh


def _model_cfg(phi_deg: float) -> dict:
    """UD 0 deg laminate in the production form (Rust ``Laminate``), fibres along ``span_direction`` at ``phi`` from +x."""
    phi = np.radians(phi_deg)
    numad = {
        "materials": [{"name": "cfrp", "density": RHO,
                       "elastic": {"E": [E1, E2, E2], "G": [G12, G23, G23], "nu": [NU12, NU12, NU12]}}],
        "sections": [{"elementSet": "plate", "layup": [["cfrp", H / 4, 0.0]] * 4}],
    }
    return {
        "elements": {"element_family": ElementFamily.SHELL, "properties": build_rust_properties(numad),
                     "span_direction": (float(np.cos(phi)), float(np.sin(phi)), 0.0)},
        "solver": {"time_step": 0.01, "total_time": 1.0, "beta": 0.25, "gamma": 0.5},
    }


@pytest.fixture(scope="module")
def cases() -> dict:
    out = {}
    for name, (shift, triangles, phi_deg) in SHIFT.items():
        mesh, cfg = _mesh(shift, triangles), _model_cfg(phi_deg)
        edge = arbiter.nodes_at_coordinate(mesh, L, axis=0)  # ordered across the width
        weight = np.r_[0.5, np.ones(NY - 1), 0.5] / NY  # consistent nodal loads of a uniform edge traction
        force = np.zeros(6 * len(list(mesh.nodes)))
        force[[6 * i for i in edge]] = FORCE * weight
        u = arbiter.solve_static(mesh, cfg, fixed_dofs=arbiter.fixed_dofs_from_node_set(mesh, "clamped"),
                                 nodal_loads_list=[arbiter.nodal_loads_from_vector(force)])
        domain = MeshAssembler(mesh=mesh, model=cfg)
        res = StressRecovery(domain, u).compute_element_stresses(location=StressLocation.MIDDLE, stress_type=StressType.TOTAL)
        pos = {n.id: (n.x, n.y) for n in domain.nodes}
        centroids = np.array([np.mean([pos[i] for i in e.node_ids], axis=0) for e in domain.elements])
        k = int(np.argmin(np.linalg.norm(centroids - [L / 2, B / 2], axis=1)))
        out[name] = {"tip_ux": float(weight @ np.array([u[6 * i] for i in edge])), "sigma_1": float(res.sigma_1[k]),
                     "sxx": float(res.sigma_xx[k]), "syy": float(res.sigma_yy[k]), "sxy": float(res.sigma_xy[k])}
        phi = np.radians(phi_deg)
        out[name]["ref"] = SIGMA_REF * np.array([np.cos(phi) ** 2, np.sin(phi) ** 2, -np.sin(phi) * np.cos(phi)])
        print(f"{name}: tip u_x {out[name]['tip_ux']:.6e} m (ref {U_REF:.6e}); centre element laminate-axes "
              f"sxx/syy/sxy = {out[name]['sxx'] / 1e6:.4f} / {out[name]['syy'] / 1e6:.4f} / {out[name]['sxy'] / 1e6:.4f} MPa; "
              f"sigma_1 {out[name]['sigma_1'] / 1e6:.4f} MPa (ref {SIGMA_REF / 1e6:.4f})")
    return out


@pytest.mark.parametrize("name", ON_AXIS)
def test_stiffness_follows_span_direction(cases: dict, name: str) -> None:
    assert cases[name]["tip_ux"] == pytest.approx(U_REF, rel=TOL_U)


@pytest.mark.parametrize("name", list(SHIFT))
def test_ply_principal_stress_is_the_applied_fibre_stress(cases: dict, name: str) -> None:
    assert cases[name]["sigma_1"] == pytest.approx(SIGMA_REF, rel=TOL_CLT)


@pytest.mark.parametrize("name", list(SHIFT))
def test_ply_stress_components_are_in_the_laminate_axes(cases: dict, name: str) -> None:
    got = np.array([cases[name][k] for k in ("sxx", "syy", "sxy")])
    assert got == pytest.approx(cases[name]["ref"], abs=TOL_CLT * SIGMA_REF)
