"""T15v prep: run the gmsh mesher once per chord division and keep the raw arrays (what GmshBladeMesh._arrays returns) in an npz outside the repo,
so the variant jobs (diag_variant.py) skip the 2-5 min meshing; report the web layup facts the V1 / V2 definitions rest on.

usage: python prep_arrays.py <case/solid.yaml> <workdir> <arrays.npz> <web_layup.json>
Mesh configuration = the one FSIRunner builds from the case yaml (gmsh_blade_from_config on mesh.generator.params); describe() is printed.
"""
from __future__ import annotations

import json
import logging
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import diag_keff as DK  # noqa: E402


def main() -> int:
    solid, work, out_npz, out_json = (Path(a) for a in sys.argv[1:5])
    logging.getLogger().setLevel(logging.WARNING)
    import aeroelast  # noqa: PLC0415
    from aeroelast.solvers.fsi.runner import FSIRunner  # noqa: PLC0415

    DK.stamp(f"aeroelast from {aeroelast.__file__}")
    work.mkdir(parents=True, exist_ok=True)
    runner = FSIRunner(str(solid), working_dir=str(work))
    gen = runner._gmsh_blade_generator(runner.config.mesh.generator.params)
    DK.stamp(f"mesh configuration: {gen.describe()}")
    arrays = gen._arrays()
    np.savez(out_npz, **arrays)
    DK.stamp(f"arrays saved {out_npz}: nodes {len(arrays['nodes'])} elements {len(arrays['elements'])} keys {sorted(arrays)}")
    tables = json.loads(bytes(arrays["tables_json"]).decode())
    surf = np.array([str(s) for s in arrays["surfaces"]])
    lid = np.asarray(arrays["layup_id"])
    el = np.asarray(arrays["elements"])
    par = np.asarray(arrays["params"], float)
    z = np.asarray(arrays["nodes"], float)[:, 2]
    rep: dict = {"describe": gen.describe(), "nodes": int(len(z)), "elements_raw": int(len(el)), "materials": {m: v["rho"] for m, v in tables["materials"].items()}, "webs": {}}
    for w in sorted(s for s in set(surf) if s.startswith("web")):
        ids = np.nonzero(surf == w)[0]
        rows = []
        for lu in sorted({int(lid[k]) for k in ids}):
            ks = ids[lid[ids] == lu]
            layers = tables["layups"][lu]
            eta_max = np.nanmax(par[ks, :, 0], axis=1)
            eta_min = np.nanmin(par[ks, :, 0], axis=1)
            zz = np.array([z[el[k][el[k] >= 0]] for k in ks], dtype=object)
            rows.append({"layup": lu, "n_el": int(len(ks)), "layers": [[m, round(t * 1e3, 5), a] for m, t, a in layers], "total_mm": round(sum(t for _, t, _ in layers) * 1e3, 5),
                         "eta_min": float(eta_min.min()), "eta_max": float(eta_max.max()), "z_min": float(min(v.min() for v in zz)), "z_max": float(max(v.max() for v in zz))})
        rows.sort(key=lambda r: r["z_max"])
        rep["webs"][w] = {"n_elements": int(len(ids)), "distinct_layups": len(rows), "layups_by_z": rows}
        DK.stamp(f"{w}: {len(ids)} elements, {len(rows)} distinct layups; last 8 by z (layup, total mm, z range, layers):")
        for r in rows[-8:]:
            print(f"    SEC{r['layup']:4d} n={r['n_el']:3d} total {r['total_mm']:9.4f} mm z {r['z_min']:.4f}..{r['z_max']:.4f} eta {r['eta_min']:.5f}..{r['eta_max']:.5f} {r['layers']}", flush=True)
        full = [r for r in rows if r["total_mm"] > 20.0]
        if full:
            f = full[-1]
            print(f"    last full-laminate layup SEC{f['layup']} total {f['total_mm']} mm up to z {f['z_max']:.4f} (eta {f['eta_max']:.5f})", flush=True)
    out_json.write_text(json.dumps(rep, indent=1) + "\n")
    sys.stdout.flush()
    os._exit(0)


if __name__ == "__main__":
    sys.exit(main())
