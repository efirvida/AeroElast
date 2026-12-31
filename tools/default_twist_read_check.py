"""What the BEM participant reads when a case names no `bem.twist_estimator`, on three real blades.

    scripts/aeroenv.sh python tools/default_twist_read_check.py iea15|task47|iea22

`iea15` and `task47` build the participant of a committed case with the key removed. `iea22` has no BEM case, so the box read is built
directly on its mesh, at the middle of 53 equal strips.
"""
import os
import sys
from pathlib import Path

import numpy as np
import yaml

from aeroelast.cli.run_bem_fsi import _build_mesh
from aeroelast.solvers.bem import fsi_participant as fp
from aeroelast.solvers.bem.box_cut import BoxCut

REPO = Path(__file__).resolve().parents[1]
CASES = {"iea15": "cases/l5_twoway_rated/t126_cut_n20/fluid.yaml", "task47": "cases/task47/v22_n20/fluid.yaml", "iea22": "cases/l5_twoway_rated/t126_cut_n20/fluid.yaml"}


def main(name: str) -> None:
    case = REPO / CASES[name]
    cfg = yaml.safe_load(case.read_text())
    cfg["config_file"] = str(case.parent / cfg["config_file"])
    cfg["output"]["folder"] = os.environ.get("TMPDIR", "/tmp") + "/unused"
    cfg["bem"].pop("twist_estimator", None)
    if name == "iea22":
        blade = next((REPO / "tests").rglob("IEA-22-280-RWT.yaml"))
        st = [cfg]
        while st:
            q = st.pop()
            for k, v in q.items():
                if k == "yaml_file":
                    q[k] = str(blade)
                elif isinstance(v, dict):
                    st.append(v)
    mesh, full, *_ = _build_mesh(cfg, case)
    print(name, "coupling mesh", len(mesh.nodes), "nodes", flush=True)
    if name != "iea22":
        p = fp.build_from_config(mesh, cfg, viz_mesh=full)
        print(name, "reads", p.twist_estimator_effective, "|", p.twist_estimator_reason, "| strips", len(p._strip_centres), "| read the ring:", p.box_cut_fallback_strips or p.flat_cut_fallback_strips)
        return
    x = np.asarray(mesh.coords_array, float)
    span = np.array([0.0, 0.0, 1.0])
    index = mesh.node_id_to_index
    cap = [index[i] for e in full.element_sets["TipCapEls"].elements for i in e.node_ids if i in index]
    tip = float(x[cap][:, 2].min())
    box = BoxCut(x, fp.skin_corner_rows(mesh), fp.web_junction_edges(mesh, full), span, np.cross([0.0, 1.0, 0.0], span), tip)
    root = float(x[:, 2].min())
    heights = root + (tip - root) * (np.arange(53) + 0.5) / 53
    missing = [k for k, h in enumerate(heights) if box.operator(float(h)) is None]
    print(name, f"box cut from {box.full_heights[0]:.2f} to {box.box_end:.2f} m, tip section {tip:.2f} m; strips without a box: {missing}")


if __name__ == "__main__":
    main(sys.argv[1])
