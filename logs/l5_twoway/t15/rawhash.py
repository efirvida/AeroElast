import sys, hashlib, time
import numpy as np
from aeroelast.models.blade.numad.mesh_gen.gmsh_skin import generate_mesh_gmsh
from aeroelast.models.blade.numad.objects.blade import Blade
import aeroelast; print("from", aeroelast.__file__)
b = Blade(); b.read_yaml("tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml")
t = time.time()
raw = generate_mesh_gmsh(b.windio2_topology, 0.25, with_materials=True, chord_divisions=20, span_aspect=1.0, min_band_elements=2, min_band_fraction=1.0, eta_bounds=(0.0, 1.0))
nodes = np.asarray(raw.nodes, float)
els = np.array([list(e) + [-1] * (4 - len(e)) for e in raw.elements])
h = hashlib.sha256(nodes.tobytes() + els.tobytes()).hexdigest()
print("N20 nodes", len(nodes), "elements", len(els), "sha256", h[:20], "t", round(time.time() - t), "s")
