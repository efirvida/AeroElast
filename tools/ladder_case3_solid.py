#!/usr/bin/env python3
"""Solid process of FSI analytic ladder case 3: the production rotor solver on the isotropic box wing.

``aeroelast solid.yaml`` builds ``FSIRunner`` and runs it.  For an isotropic ``material:`` + ``elements.thickness`` YAML the
runner leaves ``_blade_properties`` empty, the assembler takes its "legacy isotropic path" (no Rust mesh, assembler.py:468-)
and the rotor solver stops at ``self.domain._node_dofs_map[...]`` (rotor.py:1435: ``_node_dofs_map`` is ``None`` without a Rust
mesh).  The production rotor solver is only reachable through the properties-map path the composite blade uses
(``runner.py:1229``: ``model_config["elements"]["properties"] = self._blade_properties``).

This driver therefore runs the **unmodified** ``FSIRunner`` and sets ``_blade_properties`` itself, after ``_create_material``,
to the isotropic property dictionary the assembler accepts for an element set (the shape of ``build_rust_properties`` for an
isotropic section) on the mesh's one element set ``walls``.  Solver, Newmark stepper, damping, preCICE hot loop: all production.
No ``src`` file is touched; the missing isotropic route is reported as a seam in the case 3 report.
"""

import argparse
import logging
import sys
from pathlib import Path


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("config")
    parser.add_argument("--workdir", default=None)
    args = parser.parse_args(argv)
    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s", datefmt="%H:%M:%S"
    )

    import aeroelast
    from aeroelast.solvers.fsi.runner import FSIRunner

    class BoxFSIRunner(FSIRunner):
        def _create_material(self):
            material = super()._create_material()
            elements = self.config.elements
            self._blade_properties = {
                "walls": {
                    "type": "isotropic",
                    "e": float(self.config.material.E),
                    "nu": float(self.config.material.nu),
                    "rho": float(self.config.material.rho),
                    "thickness": float(elements.thickness),
                    "shear_correction": 5.0 / 6.0
                    if elements.shear_correction is None
                    else float(elements.shear_correction),
                    "drilling_scale": 1.0
                    if elements.drilling_scale is None
                    else float(elements.drilling_scale),
                }
            }
            return material

    logging.info("[ladder case 3] aeroelast from %s", aeroelast.__file__)
    try:
        BoxFSIRunner(str(Path(args.config).resolve()), args.workdir).run()
    except Exception:
        logging.exception("solid participant failed")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
