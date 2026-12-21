"""W1: export SONATA's section mesh (cells: MatID, area, theta_1, theta_3, node xy) at one eta. Runs in the sonata or sonata2021 env.
  python tools/l3_w1_sonata_export.py YAML ETA OUT.json [mesh_resolution] [--cutoff-style N]

``--cutoff-style N`` (``cutoff_style`` of SONATA's ``Blade(...)``: 0 step, 1 linear, 2 round, 3 Bezier) is ALWAYS passed to SONATA; without the option the adopted value 0 is passed
(odd/tasks/sonata-style0-adoption.md T1), ``--cutoff-style 2`` is the control (SONATA's former default).  The style is stored in OUT.json (``cutoff_style``).  An existing OUT.json is
rewritten only when it records the same style; one that records another style, or none (every file written before T1: style 2 by default but unrecorded), is REFUSED before SONATA is
loaded, so a stored product is never overwritten (give a new OUT.json).  After meshing, the style is read back from the section SONATA built and a mismatch / absent attribute stops the run (exit 1, nothing written).  Option parsing and guards:
``tools/l7n_sonata.py``."""
import json
import os
import sys

from l7n_sonata import json_cutoff_style, refuse_unless_style, split_cutoff_style, verify_cutoff_style


def load_sonata():
    """SONATA's ``Blade``; the only place SONATA is imported (the test boundary)."""
    import matplotlib

    matplotlib.use("Agg")
    from SONATA.classBlade import Blade

    return Blade


def main(argv=None):
    argv, style = split_cutoff_style(sys.argv[1:] if argv is None else argv)
    if len(argv) < 3:
        raise SystemExit(__doc__)
    yaml, eta, out = argv[0], float(argv[1]), argv[2]
    res = int(argv[3]) if len(argv) > 3 else 400
    if os.path.exists(out):
        refuse_unless_style(out, json_cutoff_style(out), style)
    Blade = load_sonata()
    flags = {"flag_wt_ontology": True, "flag_ref_axes_wt": True, "attribute_str": "MatID", "flag_plotDisplacement": False,
             "flag_plotTheta11": False, "flag_wf": False, "flag_lft": False, "flag_topo": True, "mesh_resolution": res,
             "flag_recovery": False}
    job = Blade(name="w1", filename=yaml, flags=flags, stations=[eta], cutoff_style=style)
    job.blade_gen_section(topo_flag=True, mesh_flag=True, split_quads=True)
    verify_cutoff_style(job, style, eta)
    sec = job.sections[0][1]

    def xy(n):
        for a in ("coordinates", "xy"):
            if hasattr(n, a):
                return [float(v) for v in getattr(n, a)[:2]]
        return [float(n.x), float(n.y)]

    cells = [{"mat": int(c.MatID), "area": float(c.area), "th1": float(c.theta_1[0]), "th3": None if c.theta_3 is None else float(c.theta_3),
              "xy": [xy(n) for n in c.nodes]} for c in sec.mesh]
    names = {int(k): getattr(m, "name", str(k)) for k, m in job.materials.items()}
    json.dump({"yaml": yaml, "eta": eta, "res": res, "cutoff_style": style, "names": names, "cells": cells}, open(out, "w"))
    print("cutoff_style", style, "cells", len(cells), "total area", sum(c["area"] for c in cells))


if __name__ == "__main__":
    main()
