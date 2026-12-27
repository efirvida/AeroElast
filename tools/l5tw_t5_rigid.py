"""L5 two-way T5: the rigid twin of the production two-way run (same BEM, structure frozen, zero displacement).

    scripts/aeroenv.sh python tools/l5tw_t5_rigid.py <fluid.yaml> <out.json>

Builds the participant exactly as ``aeroelast-bem-fsi`` does (``run_bem_fsi._build_mesh`` -> ``build_from_config``, same yaml as the
flexible run) and evaluates ``BEMFSIParticipant._compute_forces`` on a zero displacement field: the production zero-displacement
branch (reference solver and projector).  Records the integrated rotor loads (thrust, torque, power; the engine's azimuth-averaged
``rotor.evaluate``), the reference strip radii and twist (the abscissa and datum of the flexible runs' sectional csv), the twist
sense of the participant, the mesh and the section-weight mode.  No preCICE, no structure.

T140 (2026-12-27): NOT pinned to ``twist_estimator: ring`` through ``tools/l5tw_t136_pin.py``, on purpose.  The record is taken on a zero
displacement, where ``_compute_forces`` takes the reference solver and projector and reads no section rotation: thrust, torque, power and
the nodal force sum are bitwise the same for ``ring``, ``flat_cut`` and an absent key (``tools/tests/test_l5tw_t140_pins.py``; on a
stored blade case ``logs/l5_twoway/t140/pin_proof.json``).  A pin would only add a key to ``bem_cfg`` of the record, and this tool is also
given cases written after T127, where an absent key really is ``flat_cut``.  The estimator the case asks for is whatever ``bem_cfg`` shows.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import yaml

REPO = Path(__file__).resolve().parents[1]


def rigid_record(cfg_path: Path) -> dict:
    from aeroelast.cli import run_bem_fsi as cli
    from aeroelast.solvers.bem.fsi_participant import build_from_config

    cfg = yaml.safe_load(cfg_path.read_text())
    yaml_dir = cfg_path.parent
    for key in ("config_file", "blade_file"):
        if key in cfg and not Path(cfg[key]).is_absolute():
            cfg[key] = str((yaml_dir / cfg[key]).resolve())
    mesh, viz_mesh, element_properties = cli._build_mesh(cfg, cfg_path)
    part = build_from_config(mesh, cfg, viz_mesh=viz_mesh, element_properties=cli._effective_element_properties(cfg, element_properties))
    forces, res = part._compute_forces(np.zeros((len(part._ref_coords), 3)))
    return {
        "yaml": str(cfg_path),
        "nodes": int(len(mesh.nodes)),
        "elements": int(len(mesh.elements)),
        "section_weights_mode": str(part.section_weights_mode),
        "twist_mesh_to_bem": float(part._twist_mesh_to_bem),
        "thrust_N": float(res.thrust),
        "torque_Nm": float(res.torque),
        "power_W": float(res.power),
        "omega_rad_s": float(part._current_omega),
        "r_m": [float(x) for x in res.r],
        "twist_ref_deg": [float(x) for x in res.twist_deg],
        "force_sum_N": [float(x) for x in np.asarray(forces).sum(0)],
        "bem_cfg": {k: part._bem_cfg[k] for k in sorted(part._bem_cfg) if isinstance(part._bem_cfg[k], (int, float, bool, str))},
    }


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2:
        print(__doc__)
        return 2
    rec = rigid_record(Path(argv[0]).resolve())
    Path(argv[1]).parent.mkdir(parents=True, exist_ok=True)
    Path(argv[1]).write_text(json.dumps(rec, indent=1))
    print(f"rigid: thrust {rec['thrust_N'] / 1e6:.4f} MN, torque {rec['torque_Nm'] / 1e6:.4f} MN m, power {rec['power_W'] / 1e6:.4f} MW, "
          f"{rec['nodes']} nodes, twist sense {rec['twist_mesh_to_bem']:+.0f}, weights {rec['section_weights_mode']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
