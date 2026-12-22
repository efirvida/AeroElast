"""L5 T99 (logs/l5_twoway/t99/README.md sections 2 and 3): the mesh of ``l5tw_t99_mesh`` -> b3_secfem -> the 6x6 K in the BeamDyn frame.

Runs in ``$SCRATCH/envs/t99_secfem`` (dolfinx 0.11, b3_secfem 0.1.0, installed non-editable from its own clone).  b3_secfem is imported lazily: ``import l5tw_t99_solve`` works without it, ``solve_mesh`` needs it.

API used (read from the installed source, not recalled; README section 0): ``b3_secfem.SectionInput(mesh_path, degree, linear_solver, per_cell_material, per_cell_beta_deg, per_cell_alpha_deg)``,
``IsotropicMaterial(E, nu, rho)``, ``OrthotropicMaterial(E1, E2, E3, G12, G13, G23, nu12, nu13, nu23, rho)`` (axis 1 = fibre, 2 = in-ply transverse, 3 = ply normal), ``b3_secfem.solve(SectionInput) -> SectionResult``
(``K``, ``M`` 6x6 in [Fx, Fy, Fz, Mx, My, Mz]; ``shear_center`` = (-S[5,1], S[5,0]) / S[5,5]).  Placement ``R = Rz(beta) Ry(alpha)``: alpha = 90 puts the fibre along the beam, beta = the angle of the wall normal
(``l5tw_t99_mesh.beta_deg_from_normal``).  The mesh is fed in (x, y) = (-h, c) (``to_secfem_xy``), so K IS the BeamDyn-frame 6x6.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t99_mesh as MS  # noqa: E402


def write_tri_xdmf(path, nodes_xy: np.ndarray, tris: np.ndarray, tags: np.ndarray) -> None:
    """Triangle mesh straight from arrays (meshio; cells written in INPUT order, which is what the per-cell material mapping of b3_secfem relies on)."""
    import meshio

    pts = np.zeros((len(nodes_xy), 3))
    pts[:, :2] = nodes_xy
    meshio.write(str(path), meshio.Mesh(points=pts, cells=[("triangle", np.asarray(tris, dtype=np.int64))], cell_data={"cell_tags": [np.asarray(tags, dtype=np.int32)]}), file_format="xdmf")


def secfem_material(spec: dict):
    from b3_secfem import IsotropicMaterial, OrthotropicMaterial

    if spec["kind"] == "iso":
        return IsotropicMaterial(E=spec["E"], nu=spec["nu"], rho=spec["rho"], name=spec["name"])
    return OrthotropicMaterial(E1=spec["E1"], E2=spec["E2"], E3=spec["E3"], G12=spec["G12"], G13=spec["G13"], G23=spec["G23"], nu12=spec["nu12"], nu13=spec["nu13"], nu23=spec["nu23"], rho=spec["rho"],
                               name=spec["name"])


def solve_mesh(mesh: MS.Mesh, materials: dict, workdir, *, swap: bool = False, degree: int = 2, linear_solver: str = "lu") -> dict:
    """K (6x6, BeamDyn frame), M, b3_secfem's own centres and the timing for ``mesh``.  ``materials`` maps a name of ``mesh.material_names`` to its spec (``yaml_materials`` format).
    ``swap`` rotates the orientation by 90 deg (hoop and normal exchanged: sensitivity S2)."""
    from b3_secfem import SectionInput, solve

    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    xy = MS.to_secfem_xy(mesh.nodes)
    path = workdir / "section.xdmf"
    write_tri_xdmf(path, xy, mesh.tris, mesh.mat)
    mats = [secfem_material(materials[n]) for n in mesh.material_names]
    beta = MS.beta_deg_from_normal(mesh.normal) + (90.0 if swap else 0.0)
    alpha = np.array([90.0 if materials[mesh.material_names[k]]["kind"] == "orth" else 0.0 for k in mesh.mat])
    inp = SectionInput(mesh_path=path, degree=degree, linear_solver=linear_solver, per_cell_material=[mats[k] for k in mesh.mat], per_cell_beta_deg=beta, per_cell_alpha_deg=alpha)
    t0 = time.time()
    res = solve(inp)
    return {"K": np.asarray(res.K), "M": np.asarray(res.M), "shear_center_secfem_xy": tuple(res.shear_center), "elastic_center_decoupling_xy": tuple(res.elastic_center_decoupling), "seconds": time.time() - t0,
            "n_tris": int(len(mesh.tris)), "n_nodes": int(len(mesh.nodes)), "degree": degree, "linear_solver": linear_solver}
