"""Twist of the box between the webs in a finished coupled run (open item of logs/task47/PRESET.md), with the production read as the check.

    scripts/aeroenv.sh python tools/task47_box.py RUN OUT.json
"""
import json
import sys
from pathlib import Path

import numpy as np
import yaml


def main(run: Path, out: Path) -> None:
    import meshio
    from scipy.spatial import cKDTree

    from aeroelast.cli import run_bem_fsi as cli
    from aeroelast.solvers.bem.fsi_participant import build_from_config

    path = run / "case/fluid.yaml"
    field = meshio.read(run / "results/60/fields.vtu")
    name = "U"
    disp = np.asarray(field.point_data[name])[:, :3]  # the points of the file are the deformed ones
    rec, mesh = {"run": str(run), "field": name}, None
    for estimator in ("flat_cut", "box_skin"):
        cfg = yaml.safe_load(path.read_text())
        cfg["config_file"] = str(path.parent / cfg["config_file"])
        cfg["bem"]["twist_estimator"] = estimator
        if mesh is None:
            mesh, viz, props = cli._build_mesh(cfg, path)
        part = build_from_config(mesh, cfg, viz_mesh=viz, element_properties=cli._effective_element_properties(cfg, props))
        gap, idx = cKDTree(field.points - disp).query(part._ref_coords)
        assert gap.max() < 1e-6, gap.max()
        U = disp[idx]
        rec[estimator] = [float(np.degrees(part._strip_rotation(U, k, None))) for k in range(len(part._strip_ring_indices))]
        rec["sense"] = float(part._twist_mesh_to_bem)
        rec[f"{estimator}_strips_on_ring"] = [int(k) for k in (part.flat_cut_fallback_strips or part.box_skin_fallback_strips)]
    stored = np.genfromtxt(run / "bem_fsi_results/60/bem_sectional.csv", delimiter=",", skip_header=1)
    rec["r_m"], rec["stored_twist_deg"] = stored[:, 0].tolist(), stored[:, 3].tolist()
    out.write_text(json.dumps(rec, indent=1))
    print("done", out)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
