#!/usr/bin/env python3
"""Fluid process of FSI analytic ladder case 3: the production BEM-FSI participant with the synthetic strip law.

``aeroelast-bem-fsi`` builds a ``BEMFSIParticipant`` from a YAML and runs it; this driver does the same with
``SyntheticStripParticipant`` (tests/support/synthetic_strip_aero.py), which replaces only the aerodynamic law.  The preCICE loop
is ``BEMFSIParticipant.run``, unchanged.

Usage::

    ladder_case3_fluid.py fluid.yaml --workdir CASE_DIR
"""

import argparse
import logging
import os
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))  # tests.support, like the pytest rootdir


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("config")
    parser.add_argument("--workdir", default=None)
    parser.add_argument(
        "--log-level", default="INFO", choices=["DEBUG", "INFO", "WARNING", "ERROR"]
    )
    args = parser.parse_args(argv)
    logging.basicConfig(
        level=getattr(logging, args.log_level),
        format="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%H:%M:%S",
    )

    config_path = Path(args.config).resolve()
    workdir = Path(args.workdir).resolve() if args.workdir else config_path.parent
    cfg = yaml.safe_load(config_path.read_text())
    cfg["config_file"] = str((config_path.parent / cfg["config_file"]).resolve())
    os.chdir(workdir)

    import aeroelast
    from aeroelast.core.mesh.model import MeshModel
    from tests.support.synthetic_strip_aero import build_synthetic_participant

    logging.info("[ladder case 3] aeroelast from %s", aeroelast.__file__)
    mesh = MeshModel.load(cfg["mesh_file"], format="hdf5")
    participant = build_synthetic_participant(mesh, cfg)
    logging.info(
        "[ladder case 3] participant: %d nodes, %d strips, twist sense %+.0f, section weights %s, wall flow %s, twist feedback %s",
        len(mesh.nodes),
        len(participant._strip_node_indices),
        participant._twist_mesh_to_bem,
        participant.section_weights_mode,
        bool(cfg["bem"].get("wall_flow_realisation", False)),
        bool(cfg["bem"].get("deformed_twist", True)),
    )
    try:
        participant.run()
    except Exception:
        logging.exception("synthetic fluid participant failed")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
