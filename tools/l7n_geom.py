"""T71 / S48 (1): geometry check of the tip-load arm: ring centroid of the shell mesh (N15) vs the BeamDyn reference-axis point r0(z) used for the unit loads, and the arm of the tip load.
    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python tools/l7n_geom.py"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7k_shell as S  # noqa: E402
import twist_p1 as tp  # noqa: E402
from l7l_rings import mesh_rings, skin_wall_edges  # noqa: E402
from tests.support.v2_blade import build_v2_blade  # noqa: E402

bp = S.bp
mesh, props = build_v2_blade(0.25, skin_reference="mid", mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=15)
X = np.asarray(mesh.coords_array, float)
kp = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
skin = np.unique(skin_wall_edges(mesh))
rings = [r[np.isin(r, skin)] for r in mesh_rings(mesh)]
rings = [r for r in rings if len(r) >= 8]
zb = np.array([X[r, 2].mean() for r in rings])
tip = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])
r0t = bp.ref_axis_mesh(kp, float(X[tip, 2].mean()))[0]
print("tip load point r0t (x edge, y flap) =", np.round(r0t[:2], 3), " TipNodes centroid", np.round(X[tip, :2].mean(0), 3))
print("z     ring centroid (x,y)   r0(z) (x,y)     centroid - r0     arm_y(tip - r0)  arm_x")
for z0 in (25, 40, 55, 70, 85, 100, 110):
    k = int(np.argmin(np.abs(zb - z0)))
    c = X[rings[k], :2].mean(0)
    r0 = bp.ref_axis_mesh(kp, float(zb[k]))[0]
    print(f"{zb[k]:6.2f} ({c[0]:+.3f},{c[1]:+.3f})  ({r0[0]:+.3f},{r0[1]:+.3f})  ({c[0] - r0[0]:+.3f},{c[1] - r0[1]:+.3f})   {r0t[1] - r0[1]:+.3f}  {r0t[0] - r0[0]:+.3f}")
