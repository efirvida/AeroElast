"""T16: digest of the mesh GmshBladeMesh builds (usage: t16_digest.py <chord_divisions> <web_min_thickness|none>).

Prints sha256 of node coordinates, element connectivity (by node position), every node / element set (member positions) and every section (layup by
element), plus the counts.  With the option off the same command on the base commit's src and on the changed src must print the same digests."""
import hashlib
import json
import sys

import numpy as np

from aeroelast.core.mesh.gmsh_blade import GmshBladeMesh

N = int(sys.argv[1])
kw = {} if sys.argv[2] == "none" else {"web_min_thickness": float(sys.argv[2])}
Y = "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
gen = GmshBladeMesh(Y, chord_divisions=N, span_aspect=1.0, h_range=(0.05, 0.25), skin_reference="mid", **kw)
mesh = gen.generate(renumber="rcm")
pos = {n.id: i for i, n in enumerate(mesh.nodes)}
eid = {id(e): k for k, e in enumerate(mesh.elements)}
h = lambda b: hashlib.sha256(b).hexdigest()  # noqa: E731
coords = np.ascontiguousarray(np.array([n.coords for n in mesh.nodes], float))
conn = json.dumps([[pos[getattr(n, "id", n)] for n in e.nodes] for e in mesh.elements]).encode()
esets = json.dumps({k: sorted(eid[id(e)] for e in v.elements) for k, v in sorted(mesh.element_sets.items()) if not k.startswith("SEC")}).encode()
nsets = json.dumps({k: sorted(pos[i] for i in v.nodes) for k, v in sorted(mesh.node_sets.items())}).encode()
sec = {}
for s in mesh.numad_mesh_data["sections"]:
    for e in mesh.element_sets[s["elementSet"]].elements:
        sec[eid[id(e)]] = s["layup"]
secb = json.dumps([sec[k] for k in range(len(eid))]).encode()
print(f"{gen.describe()}")
print(f"nodes {mesh.node_count} elements {mesh.elements_count} sections {len(mesh.numad_mesh_data['sections'])}")
print("coords", h(coords.tobytes()))
print("connectivity", h(conn))
print("element_sets", h(esets))
print("node_sets", h(nsets))
print("layup_per_element", h(secb))
print("materials", h(json.dumps(mesh.numad_mesh_data["materials"], sort_keys=True).encode()))
if getattr(gen, "web_floor", None):
    print("web_floor", json.dumps(gen.web_floor))
