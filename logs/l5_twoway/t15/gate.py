import sys, time, json, yaml
import numpy as np
from aeroelast.core.mesh import gmsh_blade as G
from aeroelast.core.mesh.cone import cone_mesh, cone_pivot
import aeroelast; print("aeroelast from", aeroelast.__file__)
N = int(sys.argv[1])
p = {"yaml_file": "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml", "skin_reference": "mid", "chord_divisions": N, "span_aspect": 1.0, "h_range": [0.05, 0.25]}
g = G.gmsh_blade_from_config(p["yaml_file"], p, default_skin="oml")
print(g.describe(), "tip_cap", g.tip_cap)
t = time.time()
arrays = g._arrays()
n0 = len(arrays["elements"])
arrays = G.add_tip_cap(arrays, G.inset(arrays) if g.skin_reference == "mid" else None)
surf = np.array([str(s) for s in arrays["surfaces"]])
x = G.inset(arrays)
rep = G.final_quality_gate(arrays, x, raise_on_fail=False)
print(f"N{N}: raw elements {n0}, with cap {len(surf)}, tip_cap elements {int((surf=='tip_cap').sum())}, trim (TE,nose) {arrays.get('tip_cap_trim')}, nodes {len(x)}")
print("surfaces:", {s: int((surf == s).sum()) for s in sorted(set(surf))})
print("gate passed:", rep["passed"], "violations:", rep["violations"])
print("per-surface violations:", {s: v for s, v in rep["per_surface"].items()})
mesh, _ = G.mesh_from_arrays(arrays, "mid", renumber="rcm")
print("MeshModel nodes", mesh.node_count, "elements", mesh.elements_count, "sets TipCapEls:", len(mesh.element_sets["TipCapEls"].elements) if "TipCapEls" in mesh.element_sets else None)
# coned structure: rigid rotation about the hub; the gate metrics are rotation invariant (checked: rotate x and normals)
import numpy as np
from aeroelast.core.mesh.cone import cone_rotation
R = cone_rotation(-4.0)
c = np.array(cone_pivot(3.97))
xr = (x - c) @ R.T + c
nr = np.asarray(arrays["normals"], float) @ R.T
a2 = dict(arrays); a2["normals"] = nr
rep2 = G.final_quality_gate(a2, xr, raise_on_fail=False)
print("coned gate passed:", rep2["passed"], "violations:", rep2["violations"], "t", round(time.time() - t), "s")
