"""L5 T58 PRESERVE differential (odd/tasks/l5-two-way.md T58, S5 S11): SHA-256 of the participant's records with ``bem.deformed_load_direction`` absent or false.

    # the working tree
    PYTHONPATH=src scripts/aeroenv.sh python tools/l5tw_t58_preserve.py --out <tree.json>
    # the base commit, in a scratch directory (never committed): git archive HEAD src | tar -x -C $(mktemp -d); copy the _aeroelast .so next to it
    PYTHONPATH=<scratch>/src scripts/aeroenv.sh python tools/l5tw_t58_preserve.py --out <head.json>
    python tools/l5tw_t58_preserve.py --compare <head.json> <tree.json>

Each record builds a participant with exactly the state ``_compute_forces`` reads (a synthetic prebent blade, a real ``ForceProjector`` on a
rectangular shell mesh coned by the precone, the real BEM) and hashes ``Np, Tp, thrust, torque, power`` and the projected nodal forces for several
displacement fields and azimuths, with the key absent and with it ``false`` (key on is not part of the differential: it is meant to differ).
The script imports only ``aeroelast`` and the test helpers of ``tests/validation/bem`` (identical in both trees); it prints the digests and
exits 0.  ``--compare`` exits 1 unless every digest of the two files is identical.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]


def _digest(*arrays) -> str:
    h = hashlib.sha256()
    for a in arrays:
        a = np.ascontiguousarray(np.asarray(a, dtype=float))
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def records() -> dict:
    sys.path.insert(0, str(REPO))
    from aeroelast.core.mesh.cone import cone_directions, cone_mesh
    from aeroelast.solvers.bem import fsi_participant as fp
    from aeroelast.solvers.bem.engine import BEMSolver
    from aeroelast.solvers.bem.force_projection import ForceProjector
    from tests.validation.bem.test_force_projection import _make_rectangular_mesh
    from tests.validation.bem.test_load_frame_local_tangent import PRECONE_DEG, PREBEND_TIP, SPAN, _prebent_blade

    blade = _prebent_blade(PREBEND_TIP)
    bem_kwargs = {"hub_height": 150.0, "shear_exp": 0.0, "precone": PRECONE_DEG, "tilt": -6.0, "yaw": 0.0}
    out = {}
    for precurve in (False, True):
        for key in ("absent", "false"):
            cfg = {"wind_speed": 10.59, "omega": 0.79, "pitch": 0.0, "deformed_twist": False, "deformed_presweep": False, "deformed_precurve": precurve}
            if key == "false":
                cfg["deformed_load_direction"] = False
            mesh, _ = _make_rectangular_mesh(n_span=41, n_chord=5, span_length=SPAN, chord_length=1.0)
            span, normal = cone_directions(PRECONE_DEG)
            cone_mesh(mesh, PRECONE_DEG, (0.0, 0.0, 0.0))
            projector = ForceProjector(mesh, blade, span_direction=span, normal_direction=normal)
            p = object.__new__(fp.BEMFSIParticipant)
            p._bem_cfg = dict(cfg)
            p._blade_aero = blade
            p._bem_solver_kwargs = dict(bem_kwargs)
            p._bem_solver = BEMSolver(blade, **bem_kwargs)
            p._projector = projector
            p._span_dir, p._normal_dir = np.asarray(span, float), np.asarray(normal, float)
            coords = np.asarray(mesh.coords_array, float)
            p._ref_coords = coords
            p._strip_node_indices = [s.node_indices.copy() for s in projector._strips]
            p._strip_ring_indices = [s.node_indices.copy() for s in projector._strips]
            p._ref_r = np.asarray(blade.r, float).copy()
            p._ref_twist = np.asarray(blade.twist, float).copy()
            p._twist_mesh_to_bem = -1.0
            p._mesh_span = coords @ p._span_dir
            p._root_span = float(p._mesh_span.min())
            p._strip_span = np.array([p._mesh_span[i].mean() if len(i) else np.nan for i in p._strip_node_indices])
            p._current_omega = 0.79168
            p._azimuth_offset = 0.0
            p._partner_theta = 0.0
            z = coords @ p._span_dir
            fields = {
                "zero": np.zeros_like(coords),
                "cone_0.02": np.column_stack([np.zeros(len(z)), 0.02 * (z - p._root_span), np.zeros(len(z))]),
                "parabola": np.column_stack([0.003 * z, 4e-4 * z**2, np.zeros(len(z))]),
            }
            for fname, u in fields.items():
                for az in (0.0, 90.0):
                    p._partner_theta = np.radians(az)
                    forces, res = p._compute_forces(u)
                    out[f"precurve={precurve}|key={key}|{fname}|az={az:g}"] = _digest(res.Np, res.Tp, [res.thrust, res.torque, res.power], forces)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path)
    ap.add_argument("--compare", nargs=2, type=Path)
    a = ap.parse_args(argv)
    if a.compare:
        x, y = (json.loads(f.read_text()) for f in a.compare)
        bad = [k for k in sorted(set(x) | set(y)) if x.get(k) != y.get(k)]
        print(f"{len(x)} records in {a.compare[0].name}, {len(y)} in {a.compare[1].name}; identical SHA-256: {len(x) - len(bad)}; different: {bad}")
        return 1 if bad or not x else 0
    if not a.out:
        ap.error("--out or --compare")
    import aeroelast

    print(f"aeroelast imported from {aeroelast.__file__}")
    rec = records()
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(rec, indent=1) + "\n")
    print(f"{len(rec)} records, combined {hashlib.sha256(json.dumps(rec, sort_keys=True).encode()).hexdigest()}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
