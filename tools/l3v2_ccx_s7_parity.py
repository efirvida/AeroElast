"""CalculiX same-mesh parity of the S-7 v2 torsion case (odd/tasks/l3-v2-closure.md L51).

usage: V2_BLADE_CHORD_DIVISIONS=20 python tools/l3v2_ccx_s7_parity.py [out.json]

The mesh, the per-ply composite section, the root clamp and the tip torque nodal forces are exactly those of
``tests/validation/blade/v2/test_v2_iea15mw_s7_torsion.py``: 1000 N.m about the tip-ring normal, by
``section_torque_wall_forces``, given once to both solvers.  CalculiX runs S8R (``write_ccx_mesh(quadratic=True)``, the
only per-ply path ccx 2.20 accepts); its corner-node displacements are read back and both fields go through the same
reading, ``ring_twists_deg`` (production strip rings, skin wall-length weights, rotation about the local tangent).
Reported over 0.20-0.85 z_tip (the S-7 band) and 0.30-0.90 (legacy): shell/beam, ccx/beam and shell/ccx, plus a
per-ring table.  If ccx/beam also reads ~1.18, the S-7 red is the shell model (or the beam reference), not our solver.
"""

from __future__ import annotations

import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from aeroelast.core.mesh.io.writers import write_ccx_mesh  # noqa: E402
from aeroelast.solvers.bem.force_projection import section_torque_wall_forces  # noqa: E402
from tests.support.ccx_io import fail_ccx, parse_frd_disp, run_ccx  # noqa: E402
from tests.support.v2_blade import mesh_identity  # noqa: E402
from tests.validation.blade.v2 import test_v2_iea15mw_s7_torsion as s7  # noqa: E402

N = int(os.environ.get("V2_BLADE_CHORD_DIVISIONS", "20"))
out = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / f"logs/l3v2/ccx_s7_parity_n{N}.json"
out.parent.mkdir(parents=True, exist_ok=True)

mesh, props = s7.build_v2_blade(s7.ELEMENT_SIZE, skin_reference=s7.SKIN_REFERENCE)
print(mesh_identity(mesh), flush=True)
coords = np.asarray(mesh.coords_array, float)
n = len(coords)

# shell solver: the test's own routine (it records the tip-ring normal it loaded about)
u_sh = np.asarray(s7.run_torsion_case_v2(mesh, props, s7.MOMENT_NM), float)
normal = np.asarray(s7._LAST_NORMAL["n"], float)

# the same force vector for CalculiX, rebuilt with the same calls as run_torsion_case_v2
idx_of = mesh.node_id_to_index
tip = np.asarray(sorted(idx_of[nid] for nid in mesh.get_node_set("TipNodes").nodes), dtype=np.intp)
tip_nodes, f_tip = section_torque_wall_forces(mesh, tip, normal, props, s7.MOMENT_NM, coords=coords)
m_del = np.cross(coords[tip_nodes] - coords[tip_nodes].mean(axis=0), f_tip).sum(axis=0) @ normal
print(f"tip ring {len(tip_nodes)} nodes, delivered moment about the normal {m_del:.3f} N.m", flush=True)
node_ids = [nd.id for nd in mesh.nodes]
field = {node_ids[int(t)]: [float(f[0]), float(f[1]), float(f[2])] for t, f in zip(tip_nodes, f_tip, strict=True)}

ccx = os.environ.get("CCX_BIN") or shutil.which("ccx")
if not ccx:
    raise SystemExit("ccx not found (set CCX_BIN)")
with tempfile.TemporaryDirectory(prefix="ccx_s7_v2_", dir=os.environ.get("TMPDIR")) as tmp:
    deck = Path(tmp) / "blade.inp"
    write_ccx_mesh(mesh, str(deck), properties=props, boundary_nodeset="RootNodes", solver_type="LinearStatic",
                   quadratic=True, span_direction=(0.0, 0.0, 1.0), load_field=field)
    print(f"ccx deck written; running {ccx}", flush=True)
    proc = run_ccx(deck, ccx)
    if proc.returncode != 0:
        fail_ccx(proc, deck)
    disp = parse_frd_disp(deck.with_suffix(".frd"), list(range(1, n + 1)))
u_cx = np.zeros(6 * n)
miss = 0
for i in range(n):
    d = disp.get(i + 1)
    if d is None:
        miss += 1
        continue
    u_cx[6 * i:6 * i + 3] = np.asarray(d, float)[:3]
print(f"nodes without a ccx displacement: {miss}", flush=True)

zs, th_sh, tang = s7.ring_twists_deg(mesh, u_sh)
_, th_cx, _ = s7.ring_twists_deg(mesh, u_cx)
th_bm = s7.beam_twist_about_tangent_deg(zs, tang, normal)
ratios = {}
for name, band in (("0.20-0.85", (0.20, 0.85)), ("0.30-0.90", (0.30, 0.90))):
    sb, nb, _ = s7._band_ratio(zs, th_sh, th_bm, band)
    cb, _, _ = s7._band_ratio(zs, th_cx, th_bm, band)
    sc, _, _ = s7._band_ratio(zs, th_sh, th_cx, band)
    ratios[name] = {"shell/beam": sb, "ccx/beam": cb, "shell/ccx": sc, "rings": nb}
    print(f"band {name} ({nb} rings): shell/beam {sb:.5f}  ccx/beam {cb:.5f}  shell/ccx {sc:.5f}", flush=True)
z_tip = float(zs.max())
print("per ring: z/z_tip  shell  ccx  beam [deg]  shell/ccx", flush=True)
for z, a, b, c in zip(zs, th_sh, th_cx, th_bm, strict=True):
    print(f"  {z / z_tip:6.3f} {a:+.6f} {b:+.6f} {c:+.6f} {a / b if b else np.nan:8.4f}", flush=True)
json.dump({"N": N, "nodes": n, "mesh": mesh_identity(mesh), "normal": normal.tolist(), "ratios": ratios,
           "ccx_missing_nodes": miss, "z": zs.tolist(), "shell_deg": th_sh.tolist(), "ccx_deg": th_cx.tolist(),
           "beam_deg": th_bm.tolist()}, open(out, "w"), indent=1)
print("written", out)
