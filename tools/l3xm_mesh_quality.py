"""Mesh identity, size and quality of the chord-scaled shell mesh of a blade (odd/tasks/l3-cross-model-multiblade.md, T7, S4).

    scripts/aeroenv.sh python tools/l3xm_mesh_quality.py [--blade iea22 --chord-divisions 20]

Builds (or loads from the v2 blade cache) the mesh exactly as ``l3xm_t3_common.build_mesh`` does, then recomputes ``element_metrics`` /
``quality_gate`` of ``aeroelast.models.blade.numad.mesh_gen.gmsh_skin`` on the cached raw arrays.  The gate itself runs, and REJECTS (raises
``MeshQualityError``), while the mesh is generated; a mesh that exists in the cache has passed it.  The recomputation here reports the numbers
the gate looks at (default limits) so that the pass is a number and not an inference.  Caveat: the Jacobian is measured against each element's
own normal (the gate uses the loft's reference normal), so only the aspect-ratio and angle counts are the gate's own.

Writes ``logs/l3xm/<blade>/N<N>/mesh_quality/result.json`` and, when the cache is complete, the flag file ``$SCRATCH/tmp/l3xm/<blade>/N<N>/mesh_ready``
(read by the sbatch scripts that wait for the mesh).  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import json
import os
import time

import l3xm_blade as B
import l3xm_t3_common as C
import numpy as np


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    run = B.Run.from_args(ap.parse_args(argv))
    t0 = time.time()

    from aeroelast.models.blade.numad.mesh_gen.gmsh_skin import DEFAULT_LIMITS, element_metrics, quality_gate
    from tests.support import v2_blade as v2

    mesh, props, ident = C.build_mesh(run)  # builds and caches when cold (the gate rejects inside the generator)
    raw = v2.load_raw(0.25, yaml_file=run.blade.yaml)  # same key as build_v2_blade(0.25, "mid", yaml): chord N from V2_BLADE_CHORD_DIVISIONS
    xyz, el = np.asarray(raw["nodes"], float), np.asarray(raw["elements"])
    m = element_metrics(xyz, el)
    gate = quality_gate(m, raise_on_fail=False)
    coords = np.asarray(mesh.coords_array, float)
    skin = np.array([str(s) == "skin" for s in raw["surfaces"]])
    doc = {"blade": run.blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"),
           "nodes": int(mesh.node_count), "elements": C.element_counts(mesh), "n_elements": int(len(el)), "skin_elements": int(skin.sum()),
           "web_elements": int((~skin).sum()), "z_extent_m": [float(coords[:, 2].min()), float(coords[:, 2].max())],
           "aspect_ratio": {"max": float(m["aspect"].max()), "mean": float(m["aspect"].mean()), "p99": float(np.percentile(m["aspect"], 99))},
           "min_corner_angle_deg": float(m["min_angle"].min()), "max_quad_corner_angle_deg": float(m["max_angle"][~m["triangle"]].max()),
           "min_jacobian_sine_own_normal": float(m["jacobian"].min()), "gate_limits": DEFAULT_LIMITS, "gate_recomputed": gate,
           "gate_in_generator": "passed (the generator raises MeshQualityError on rejection; the mesh exists in the cache)",
           "elapsed_s": time.time() - t0}
    out = run.make("mesh_quality")
    (out / "result.json").write_text(json.dumps(doc, indent=1) + "\n")
    flag = run.big(create=True) / "mesh_ready"
    flag.write_text(ident + "\n")
    print(json.dumps(doc, indent=1))
    print("mesh identity:", ident)


if __name__ == "__main__":
    main()
