"""W1: SONATA 2026 on ONE section with one factor changed after meshing (the cells are edited, then ANBA4 runs on the edited mesh).
  python tools/l3_w1_sonata_variants.py YAML ETA OUT.json [mesh_resolution] [--cutoff-style N]
variants: base | noadh (adhesive cells removed) | adh_x10 / adh_x0.1 (adhesive E and G scaled via a material copy is NOT done; see note)
Only structural edits of the mesh are applied (cell deletion / MatID remap), never a change of ply data.

``--cutoff-style N`` (``cutoff_style`` of SONATA's ``Blade(...)``: 0 step, 1 linear, 2 round, 3 Bezier) is ALWAYS passed to SONATA, for every variant; without the option the adopted
value 0 is passed (odd/tasks/sonata-style0-adoption.md T1), ``--cutoff-style 2`` is the control (SONATA's former default).  The style is stored in OUT.json (``cutoff_style``).  An
existing OUT.json is rewritten only when it records the same style; one that records another style, or none (every file written before T1: style 2 by default but unrecorded), is
REFUSED before SONATA is loaded, so a stored product is never overwritten (give a new OUT.json).  After meshing, the style is read back from the section SONATA built and a mismatch / absent attribute stops the run (exit 1, nothing written).  Option parsing and guards:
``tools/l7n_sonata.py``."""
import json
import os
import sys

from l7n_sonata import json_cutoff_style, refuse_unless_style, split_cutoff_style, verify_cutoff_style


def load_sonata():
    """``(Blade, numpy)``; the only place SONATA is imported (the test boundary)."""
    import matplotlib

    matplotlib.use("Agg")
    import numpy as np
    from SONATA.classBlade import Blade

    return Blade, np


def main(argv=None):
    argv, style = split_cutoff_style(sys.argv[1:] if argv is None else argv)
    if len(argv) < 3:
        raise SystemExit(__doc__)
    yaml, eta, out = argv[0], float(argv[1]), argv[2]
    res = int(argv[3]) if len(argv) > 3 else 400
    if os.path.exists(out):
        refuse_unless_style(out, json_cutoff_style(out), style)
    Blade, np = load_sonata()
    flags = {"flag_wt_ontology": True, "flag_ref_axes_wt": True, "attribute_str": "MatID", "flag_plotDisplacement": False,
             "flag_plotTheta11": False, "flag_wf": False, "flag_lft": False, "flag_topo": True, "mesh_resolution": res,
             "flag_recovery": False}
    res_out = {"yaml": yaml, "eta": eta, "res": res, "cutoff_style": style, "variants": {}}
    for var in ("base", "noadh", "adh_as_foam"):
        job = Blade(name="w1", filename=yaml, flags=flags, stations=[eta], cutoff_style=style)
        job.blade_gen_section(topo_flag=True, mesh_flag=True, split_quads=True)
        verify_cutoff_style(job, style, eta)
        cs = job.sections[0][1]
        ids = {getattr(m, "name", k): k for k, m in job.materials.items()}
        adh, foam = ids["adhesive"], ids["medium_density_foam"]
        n0 = len(cs.mesh)
        if var == "noadh":
            cs.mesh = [c for c in cs.mesh if c.MatID != adh]
        elif var == "adh_as_foam":
            for c in cs.mesh:
                if c.MatID == adh:
                    c.MatID = foam
        job.blade_run_anbax()
        bp = job.beam_properties[0, 1]
        res_out["variants"][var] = {"TS": np.asarray(bp.TS).tolist(), "cells": n0, "cells_after": len(cs.mesh)}
        print("VARIANT", var, "cutoff_style", style, "cells", n0, "->", len(cs.mesh), "TS diag", " ".join(f"{v:.4e}" for v in np.diag(bp.TS)), flush=True)
    json.dump(res_out, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
