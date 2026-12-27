"""T17 gate on the ACTUAL run configuration (odd/tasks/l5-two-way.md T17, step 3).

    python gate_t17.py case/fluid.yaml case/solid.yaml        (cwd = the run directory, generated yamls)

fluid: the mesh the BEM participant builds, through ``aeroelast.cli.run_bem_fsi._build_mesh`` (the production entry point);
solid: the generator block of the solid yaml built with ``gmsh_blade_from_config(...).generate(renumber="rcm")`` (what
``FSIRunner._gmsh_blade_generator`` calls).  Prints describe(), node / element counts, the web-floor report and the
INFO line of the mesher ("web_min_thickness ... N web elements raised").
"""
from __future__ import annotations

import logging
import sys
import time
from pathlib import Path

import yaml


class _Grab(logging.Handler):
    def __init__(self):
        super().__init__(logging.INFO)
        self.lines = []

    def emit(self, record):
        msg = record.getMessage()
        if "web_min_thickness" in msg or "nodes=" in msg:
            self.lines.append(msg)


def main(fluid_yaml: str, solid_yaml: str) -> int:
    import aeroelast
    import _aeroelast
    from aeroelast.cli import run_bem_fsi as cli
    from aeroelast.core.mesh.gmsh_blade import gmsh_blade_from_config

    print("aeroelast from", aeroelast.__file__, "| _aeroelast from", _aeroelast.__file__)
    grab = _Grab()
    logging.getLogger().addHandler(grab)
    logging.getLogger().setLevel(logging.INFO)
    for name in ("aeroelast", "aeroelast.core.mesh.gmsh_blade"):
        logging.getLogger(name).setLevel(logging.INFO)

    ok = True
    # fluid: production path
    t = time.time()
    fpath = Path(fluid_yaml).resolve()
    cfg = yaml.safe_load(fpath.read_text())
    params = cfg["mesh"]["generator"]["params"]
    print("fluid yaml generator params:", {k: v for k, v in params.items() if k != "yaml_file"})
    mesh, viz_mesh, _props = cli._build_mesh(cfg, fpath)
    print(f"fluid (run_bem_fsi._build_mesh): coupling mesh nodes {mesh.node_count} elements {mesh.elements_count}; "
          f"full mesh nodes {viz_mesh.node_count if viz_mesh is not None else None} elements {viz_mesh.elements_count if viz_mesh is not None else None}; "
          f"{time.time() - t:.0f} s")
    for ln in grab.lines:
        print("  mesher log:", ln)
    n_changed_fluid = [ln for ln in grab.lines if "web elements raised" in ln]
    ok &= bool(n_changed_fluid) and "web_min_thickness=0.001" in " ".join(grab.lines)
    grab.lines.clear()

    # solid: the same generator call as FSIRunner
    t = time.time()
    spath = Path(solid_yaml).resolve()
    scfg = yaml.safe_load(spath.read_text())
    sp = scfg["mesh"]["generator"]["params"]
    print("solid yaml generator params:", {k: v for k, v in sp.items() if k != "yaml_file"})
    gen = gmsh_blade_from_config(sp["yaml_file"], sp, default_skin="oml")
    smesh = gen.generate(renumber="rcm")
    wf = gen.web_floor
    print("solid describe():", gen.describe())
    print(f"solid mesh nodes {smesh.node_count} elements {smesh.elements_count}; {time.time() - t:.0f} s")
    print("solid web_floor report:", {k: (v if not hasattr(v, "__len__") or len(v) < 12 else f"<{len(v)} entries>") for k, v in (wf or {}).items()})
    for ln in grab.lines:
        print("  mesher log:", ln)
    ok &= wf is not None and gen.web_min_thickness == 0.001
    print("GATE", "OK" if ok else "MISMATCH (see above)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
