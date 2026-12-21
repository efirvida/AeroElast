#!/usr/bin/env python
"""L3 / T9 (W2): dump SONATA's section mesh (cells: MatID, area, centre) and its layer table, for cap width / thickness analysis.
Works with SONATA 2026 (env conda-envs/sonata) and 2021 (env $SCRATCH/tmp/t3b/bin/env.sh). args: yaml out.npz eta [mesh_resolution] [--cutoff-style N]
Layer table = segment.LayerLst (ID, S1, S2, thickness, MatID, name) as SONATA built it.

``--cutoff-style N`` (``cutoff_style`` of SONATA's ``Blade(...)``: 0 step, 1 linear, 2 round, 3 Bezier) is ALWAYS passed to SONATA; without the option the adopted value 0 is passed
(odd/tasks/sonata-style0-adoption.md T1), ``--cutoff-style 2`` is the control (SONATA's former default).  The style is stored in the npz as the scalar array ``cutoff_style``.  An existing
npz is rewritten only when it records the same style; one that records another style, or none (every file written before T1: style 2 by default but unrecorded), is REFUSED before SONATA
is loaded, so a stored product is never overwritten (give a new out.npz).  After meshing, the style is read back from the section SONATA built and a mismatch / absent attribute stops the run
(exit 1, nothing written).  Option parsing and guards: ``tools/l7n_sonata.py``.
Not verified: whether the 2021 SONATA's ``Blade`` accepts the ``cutoff_style`` keyword (its env no longer exists; the 2026 one does, ``SONATA/classBlade.py``)."""

import os
import sys

from l7n_sonata import refuse_unless_style, split_cutoff_style, verify_cutoff_style


def load_sonata():
    """``(Blade, numpy)``; the only place SONATA is imported (the test boundary)."""
    import matplotlib

    matplotlib.use("Agg")
    import numpy as np
    from SONATA.classBlade import Blade

    return Blade, np


def npz_cutoff_style(path):
    """The ``cutoff_style`` an npz records, ``None`` when it records none (or is unreadable)."""
    import numpy as np

    try:
        with np.load(path, allow_pickle=False) as z:
            return int(z["cutoff_style"]) if "cutoff_style" in z.files else None
    except (OSError, ValueError, KeyError):
        return None


def main(argv=None):
    argv, style = split_cutoff_style(sys.argv[1:] if argv is None else argv)
    if len(argv) < 3:
        raise SystemExit(__doc__)
    yml, out, eta = argv[0], argv[1], float(argv[2])
    res = int(argv[3]) if len(argv) > 3 else 400
    target = out if out.endswith(".npz") else out + ".npz"  # np.savez appends the suffix
    if os.path.exists(target):
        refuse_unless_style(target, npz_cutoff_style(target), style)
    Blade, np = load_sonata()
    flags = {
        "flag_wt_ontology": True,
        "flag_ref_axes_wt": True,
        "attribute_str": "MatID",
        "flag_plotDisplacement": False,
        "flag_plotTheta11": False,
        "flag_wf": False,
        "flag_lft": False,
        "flag_topo": True,
        "mesh_resolution": res,
        "flag_recovery": False,
    }
    job = Blade(name="w2", filename=yml, flags=flags, stations=[eta], cutoff_style=style)
    job.blade_gen_section(topo_flag=True, mesh_flag=True, split_quads=True)
    verify_cutoff_style(job, style, eta)
    sec = job.sections[0][1]
    names = {k: getattr(m, "name", str(k)) for k, m in job.materials.items()}
    mat = np.array([c.MatID for c in sec.mesh])
    area = np.array([c.area for c in sec.mesh])
    ctr = np.array([np.mean([[n.Pnt2d.X(), n.Pnt2d.Y()] for n in c.nodes], axis=0) for c in sec.mesh])
    lay = []
    for si, seg in enumerate(sec.SegmentLst):
        for L in seg.LayerLst:
            lay.append(
                (si, int(L.ID), float(L.S1), float(L.S2), float(L.thickness), int(L.MatID), str(L.name))
            )
    np.savez(
        out,
        mat=mat,
        area=area,
        ctr=ctr,
        names=np.array([f"{k}:{v}" for k, v in names.items()]),
        lay=np.array(lay, dtype=object),
        cutoff_style=np.array(style),
        allow_pickle=True,
    )
    print("cutoff_style", style)
    for k in sorted(set(mat)):
        print("MatID", k, names.get(k), "area %.5f" % area[mat == k].sum())
    print("total %.5f" % area.sum())
    for l in lay:
        print("LAYER seg%d id%d S=[%.4f,%.4f] t=%.5f mat%d %s" % l)


if __name__ == "__main__":
    main()
