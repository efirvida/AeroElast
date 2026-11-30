"""T72 / S48: laminate AREA per unit span of the shell mesh (sum_e A_e t_e / dz over the elements of a z window, skin / web split; production gmsh N20 mid-surface mesh, 70597b5 snapshot)
vs the true cross-section area of the CalculiX solid of the same yaml layup (``res/z<z>_A8.json`` meta area): the excess of the shell is material placed twice where mid-surface stacks overlap
(web ends inside the caps, TE).  Also the web-to-web mid-surface heights.
    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python tools/l7p_shellarea.py [N] [out.json]"""
import json
import os
import sys
from pathlib import Path

import numpy as np

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
from tests.support.v2_blade import build_v2_blade  # noqa: E402

N = float(sys.argv[1]) if len(sys.argv) > 1 else 20
REPO = Path(__file__).resolve().parents[1]
mesh, props = build_v2_blade(0.25, skin_reference="mid", mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=N)
X = np.asarray(mesh.coords_array, float)
sec_of = {}
for n in props:
    for e in mesh.get_element_set(n).elements:
        sec_of[e.id] = n
skin = {e.id for e in mesh.get_element_set("allOuterShellEls").elements}
rows = {}
for z0 in (55, 70, 85, 100):
    tot = {"skin": 0.0, "web": 0.0}
    zw = 3.0
    for e in mesh.elements:
        idx = [mesh.node_id_to_index[nd.id] for nd in e.nodes]
        p = X[idx]
        zc = p[:, 2].mean()
        if abs(zc - z0) > zw:
            continue
        # element area (quad as two triangles)
        if len(idx) == 4:
            a = 0.5 * np.linalg.norm(np.cross(p[1] - p[0], p[2] - p[0])) + 0.5 * np.linalg.norm(np.cross(p[2] - p[0], p[3] - p[0]))
        else:
            a = 0.5 * np.linalg.norm(np.cross(p[1] - p[0], p[2] - p[0]))
        t = props[sec_of[e.id]].total_thickness
        tot["skin" if e.id in skin else "web"] += a * t
    area = {k: v / (2 * zw) for k, v in tot.items()}
    f = REPO / f"logs/l3v2/p7p72/res/z{z0}_A8.json"
    solid = json.loads(f.read_text())["meta"]["area"] if f.exists() else None
    rows[z0] = {"shell_skin": area["skin"], "shell_web": area["web"], "shell_total": area["skin"] + area["web"], "solid_area": solid}
    print(f"z {z0}: shell laminate area/length skin {area['skin']:.5f} web {area['web']:.5f} total {area['skin'] + area['web']:.5f} m2; solid {solid}"
          + (f"  excess {100 * ((area['skin'] + area['web']) / solid - 1):+.2f} %" if solid else ""))
out = Path(sys.argv[2]) if len(sys.argv) > 2 else REPO / "logs/l3v2/p7p72/shell_area.json"
out.write_text(json.dumps(rows) + "\n")
