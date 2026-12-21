"""sonata-style0-adoption T2 mass probe (README.md of this directory, section 3): per-layer cell area and exact layer region of SONATA's mesh, mesh only (no ANBA4).

Runs in the ``sonata`` conda env, one process per style; one json per station:

    export E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig
    python logs/sonata_style0/t2/massprobe/layer_read.py <yaml> <out_dir> <style 0|2> <eta,eta,...> [mesh_resolution=400]

Same ``Blade`` call, flags and mesh as ``tools/l7n_sonata.py`` (the style is read back from the built section with its ``verify_cutoff_style``); after ``blade_gen_section`` every layer of
every segment is read: its ``cells`` (area, count, MatIDs), and the exact area of the region between its two boundaries (``a_BSplineLst`` with the cut-off connectors, ``b_BSplineLst``)
by ``tools/sonata_style0_t2.region_area`` on the boundaries discretised with SONATA's own deflection ``1.2e-6 refL`` (``Layer.build_layer``).  Cells that belong to no layer (the core) are
listed per MatID.  A station that fails to build is recorded as FAILED and not retried.  The output directory must not exist (nothing is overwritten).
"""
import hashlib
import json
import os
import sys
import time
import traceback
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO / "tools"))
import l7n_sonata as L7  # noqa: E402
import sonata_style0_t2 as S  # noqa: E402


SPLIT_PAIRS = {}  # id(original cell) -> the triangle ``Cell.split_quads`` created from it (cleared per station)


def install_split_recorder():
    """Wrap ``Cell.split_quads`` so that it records (original, new) and otherwise behaves exactly as before (the mesh is unchanged: gate G-1 compares the areas with the stored mesh05 reads)."""
    from SONATA.cbm.mesh.cell import Cell

    original = Cell.split_quads

    def recording(self):
        res = original(self)
        if len(res) == 2:
            SPLIT_PAIRS[id(res[0])] = res[1]
        return res

    Cell.split_quads = recording


def read_section(job, mesh, deflection_factor=1.2e-6):
    from SONATA.cbm.topo.BSplineLst_utils import discretize_BSplineLst

    sec = job.sections[0][1]
    names = {int(k): getattr(m, "name", str(k)) for k, m in job.materials.items()}
    refl = float(sec.refL)
    minlen = round(refl / mesh, 5)
    defl = deflection_factor * refl
    # SONATA splits every quad into two triangles IN PLACE after meshing (``classCBM.py:388-393``, ``Cell.split_quads``): the original cell object (still in ``Layer.cells``) becomes the
    # triangle (n0, n1, n2) and the new triangle (n0, n2, n3) is only in ``sec.mesh``, so ``Layer.cells`` holds half the area of every quad.  ``install_split_recorder`` (below) records the
    # (original, new) pairs without changing the split; the new triangle is attributed to the layer of its original.  Triangles that are nobody's sibling are core cells.
    layer_objs, rows, own = [], [], {}
    for si, seg in enumerate(sec.SegmentLst):
        for ly in seg.LayerLst:
            li = len(layer_objs)
            layer_objs.append(ly)
            rows.append({"id": int(ly.ID), "segment": si, "matid": int(ly.MatID), "material": names[int(ly.MatID)], "thickness": float(ly.thickness), "S1": float(ly.S1), "S2": float(ly.S2),
                         "n_cells_in_layer_list": len(ly.cells), "cells_area_in_layer_list": float(sum(c.area for c in ly.cells)), "n_cells": 0, "cells_area": 0.0, "cell_matids": set()})
            for c in ly.cells:
                own[id(c)] = li
                if id(c) in SPLIT_PAIRS:
                    own[id(SPLIT_PAIRS[id(c)])] = li
    core, total = {}, {}
    for c in sec.mesh:
        k = names[int(c.MatID)]
        total[k] = total.get(k, 0.0) + float(c.area)
        li = own.get(id(c))
        if li is None:
            n, a = core.get(k, (0, 0.0))
            core[k] = (n + 1, a + float(c.area))
        else:
            rows[li]["n_cells"] += 1
            rows[li]["cells_area"] += float(c.area)
            rows[li]["cell_matids"].add(int(c.MatID))
    for rec, ly in zip(rows, layer_objs, strict=True):
        rec["cell_matids"] = sorted(rec["cell_matids"])
        try:
            reg = S.region_area(discretize_BSplineLst(ly.a_BSplineLst, defl), discretize_BSplineLst(ly.b_BSplineLst, defl))
            rec.update({"region_area": reg["area"], "L_a": reg["L_a"], "L_b": reg["L_b"], "closed": reg["closed"]})
        except Exception as e:  # noqa: BLE001
            traceback.print_exc()
            rec.update({"region_area": None, "region_error": f"{type(e).__name__}: {str(e)[:100]}"})
    layers = rows
    return {"refL": refl, "minLen": minlen, "mesh": mesh, "deflection": defl, "n_cells": len(sec.mesh), "layers": layers, "core_cells": {k: {"n": v[0], "area": v[1]} for k, v in core.items()},
            "total_area_by_material": total}


def main(argv):
    if len(argv) < 4:
        raise SystemExit(__doc__)
    yaml_path, out_dir, style = os.path.abspath(argv[0]), Path(argv[1]).resolve(), L7.parse_cutoff_style(argv[2])
    etas = [float(v) for v in argv[3].split(",")]
    mesh = int(argv[4]) if len(argv) > 4 else 400
    if out_dir.exists():
        raise SystemExit(f"{out_dir} exists: the probe never overwrites")
    import matplotlib

    matplotlib.use("Agg")
    from SONATA.classBlade import Blade

    install_split_recorder()
    out_dir.mkdir(parents=True)
    sha = hashlib.sha256(Path(yaml_path).read_bytes()).hexdigest()
    print("yaml", yaml_path, "sha256", sha[:12], "mesh", mesh, "cutoff_style", style, flush=True)
    flags = {"flag_wt_ontology": True, "flag_ref_axes_wt": True, "attribute_str": "MatID", "flag_plotDisplacement": False, "flag_plotTheta11": False,
             "flag_wf": False, "flag_lft": False, "flag_topo": True, "mesh_resolution": mesh, "flag_recovery": False, "c2_axis": False}  # as tools/l7n_sonata.py
    status = {}
    for eta in etas:
        t0 = time.time()
        SPLIT_PAIRS.clear()
        try:
            job = Blade(name="IEA-15-240-RWT", filename=yaml_path, flags=flags, stations=[eta], cutoff_style=style)
            job.blade_gen_section(topo_flag=True, mesh_flag=True)
            L7.verify_cutoff_style(job, style, eta)  # SystemExit on a mismatch: not caught, the job stops
            rec = read_section(job, mesh)
            rec.update({"eta": eta, "cutoff_style": style, "yaml_sha256": sha})
            (out_dir / f"eta_{eta:.6f}.json").write_text(json.dumps(rec, indent=1) + "\n")
            status[f"{eta:.6f}"] = f"ok {time.time() - t0:.0f}s"
        except Exception as e:  # noqa: BLE001
            traceback.print_exc()
            status[f"{eta:.6f}"] = f"FAILED {type(e).__name__}: {str(e)[:120]}"
        print(f"eta {eta:.6f}: {status[f'{eta:.6f}']}", flush=True)
    (out_dir / "status.json").write_text(json.dumps({"yaml_sha256": sha, "mesh_resolution": mesh, "cutoff_style": style, "status": status}, indent=1) + "\n")
    print("done", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
