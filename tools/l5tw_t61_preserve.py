"""L5 T61 PRESERVE differential (odd/tasks/l5-two-way.md T61, S5 S11): SHA-256 of the participant's records with ``bem.twist_estimator`` absent or ``ring``.

    # the working tree
    PYTHONPATH=src scripts/aeroenv.sh python tools/l5tw_t61_preserve.py --out <tree.json>
    # the base commit, in a scratch directory (never committed): git archive HEAD src | tar -x -C $(mktemp -d); copy the _aeroelast .so next to it
    PYTHONPATH=<scratch>/src scripts/aeroenv.sh python tools/l5tw_t61_preserve.py --out <head.json>
    python tools/l5tw_t61_preserve.py --compare <head.json> <tree.json>

Two families of records, each with the key absent and ``ring`` (``box_skin`` is not part of the differential: it is meant to differ), the skin tributary weights (``skin_wall_edges``) and the
equal-weight fallback:
``force|...``: a participant on a rectangular shell mesh coned by the precone with a real ``ForceProjector`` and the real BEM (``deformed_twist`` on): SHA-256 of ``r_def, twist_def, prebend, Np, Tp,
thrust, torque, power`` and the projected nodal forces, four displacement fields (zero; flap = rigid bending rotation; edge = displacement along the chord; torsion = rigid rotation about the span),
two azimuths.  The strips of that flat mesh are not closed sections, so their twist read is ``None`` (the reference twist): these records pin the force path.
``section|...``: the closed-section synthetic blade of ``tests/validation/bem/test_twist_estimator_box_skin.py``, where the section rotation is really read: SHA-256 of ``r_def, twist_def`` for the
zero, flap (rigid bending rotation about x), edge (translation along the chord growing with span), torsion (rigid rotation about the span) and torsion + a trailing-edge-panel rotation fields.  The script imports only ``aeroelast`` and the test helpers of
``tests/validation/bem`` that exist in both trees; it prints the digests.  ``--compare`` exits 1 unless every digest of the two files is identical.

PREMISE (T140, 2026-12-27).  "Key absent == ring" was true when this was written (T61) and stopped being true at T127 (commit b1778715, user decision L281): an absent key now reads ``flat_cut``.
From then on the tool died in ``section_records`` (``AttributeError: _strip_centres``: the key-less test stub was sent to the flat-cut initialiser).  It now asks the tree it imports what an
absent key reads (``absent_key_reads``): where that is the ring it records both families as before; elsewhere it records the ``ring`` family only and prints why.  A key-less record on a
post-T127 tree would be a flat-cut read, which this differential was never about; a STORED pre-T127 run is resolved by ``tools/l5tw_t136_pin.py``, not here.  ``--compare`` of a pre-T127 file
with a post-T127 one therefore lists the ``key=absent`` records as different (present in one file only): that is the changed default, reported, not hidden.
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


def absent_key_reads(fp) -> str:
    """What an absent ``bem.twist_estimator`` reads on the imported tree: ``TWIST_ESTIMATOR_DEFAULT``; a tree older than T61 has no such name and only had the ring."""
    return str(getattr(fp, "TWIST_ESTIMATOR_DEFAULT", "ring"))


def record_keys(default: str) -> tuple[str, ...]:
    """The key variants recorded: ``absent`` only where it IS the ring (module docstring, PREMISE)."""
    return ("absent", "ring") if default == "ring" else ("ring",)


def _keys() -> tuple[str, ...]:
    from aeroelast.solvers.bem import fsi_participant as fp

    default = absent_key_reads(fp)
    if default != "ring":
        print(f"absent bem.twist_estimator reads {default!r} on this tree (T127), not the ring: the key=absent records are NOT written", file=sys.stderr)
    return record_keys(default)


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
    keys = _keys()
    for weights in ("skin_arc", "equal"):
        for key in keys:
            cfg = {"wind_speed": 10.59, "omega": 0.79, "pitch": 0.0, "deformed_twist": True, "deformed_radius": True, "deformed_presweep": False, "deformed_precurve": True}
            if key == "ring":
                cfg["twist_estimator"] = "ring"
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
            p._skin_edges = fp.skin_wall_edges(mesh) if weights == "skin_arc" else None
            p._ring_weight_cache = {}
            z = coords @ p._span_dir
            x, y = coords[:, 0], coords[:, 1]
            xc = x - x.mean()
            fields = {
                "zero": np.zeros_like(coords),
                "flap": np.column_stack([np.zeros(len(z)), 0.02 * (z - p._root_span), np.zeros(len(z))]),
                "edge": np.column_stack([0.003 * (z - p._root_span), np.zeros(len(z)), np.zeros(len(z))]),
                "torsion": np.column_stack([-0.01 * y, 0.01 * xc, np.zeros(len(z))]) * (z / z.max())[:, None],
            }
            for fname, u in fields.items():
                for az in (0.0, 90.0):
                    p._partner_theta = np.radians(az)
                    r_def, twist_def = p._compute_deformed_geometry(u)
                    forces, res = p._compute_forces(u)
                    out[f"force|weights={weights}|key={key}|{fname}|az={az:g}"] = _digest(
                        r_def, twist_def, p._compute_deformed_prebend(u), res.Np, res.Tp, [res.thrust, res.torque, res.power], forces
                    )
    return {**out, **section_records()}


def section_records() -> dict:
    """The twist actually read: closed-section blade, ``_compute_deformed_geometry``, key absent and ``ring``, both weight modes."""
    from tests.validation.bem.test_twist_estimator_box_skin import _rigid_rotation, _stub, _te_panel_rotation

    out = {}
    keys = _keys()
    for weights in ("skin_arc", "equal"):
        for key in keys:
            p = _stub({} if key == "absent" else {"twist_estimator": "ring"})
            if weights == "equal":
                p._skin_edges = None
            getattr(p, "_init_twist_estimator", lambda: None)()
            c = p._ref_coords
            z = c[:, 2]
            torsion = _rigid_rotation(p)
            fields = {
                "zero": np.zeros_like(c),
                "flap": np.cross(np.array([0.04, 0.0, 0.0]), c),  # rigid rotation about x of the whole blade: bending, not torsion
                "edge": np.column_stack([0.01 * z, np.zeros(len(z)), np.zeros(len(z))]),
                "torsion": torsion,
                "torsion+te_panel": torsion + _te_panel_rotation(p),
            }
            for fname, u in fields.items():
                r_def, twist_def = p._compute_deformed_geometry(u)
                out[f"section|weights={weights}|key={key}|{fname}"] = _digest(r_def, twist_def)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path)
    ap.add_argument("--compare", nargs=2, type=Path)
    a = ap.parse_args(argv)
    if a.compare:
        x, y = (json.loads(f.read_text()) for f in a.compare)
        bad = [k for k in sorted(set(x) | set(y)) if x.get(k) != y.get(k)]
        print(f"{len(x)} records in {a.compare[0].name}, {len(y)} in {a.compare[1].name}; identical SHA-256: {len(x) - len(bad)}; different: {bad}; distinct digests in the first file: {len(set(x.values()))}")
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
