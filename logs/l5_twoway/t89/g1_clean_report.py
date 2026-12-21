"""L5 T89 G1 (logs/l5_twoway/t88/STUDY.md lines 163-166): the strip report of the mesher's own 2D cleaning on the T85 patch configuration.

Runs ONLY the first stage of the mesher (``clean_source``): the production path ``gmsh_blade_from_config(...)._arrays()`` -> ``generate_mesh_gmsh`` ->
``generate_skin_mesh`` is followed until ``clean_source`` returns; an in-process wrapper of ``gmsh_skin.clean_source`` (no file of the mesher is edited) calls the real
function with the arguments the mesher passes, records them and its ``Cleaned`` result, and stops the run.  ``mesh_chart_structured``, gmsh, the 3D mapping, the quality gate,
the webs and the solver are never reached.

    scripts/aeroenv.sh python logs/l5_twoway/t89/g1_clean_report.py --n 40        (PYTHONPATH=$SNAP/src:$PWD as scripts/slurm/l5_t85_patch.sbatch)

Output: logs/l5_twoway/t89/g1_n<N>.json (the raw report, the arguments, the row limits per station interval) and a printed summary.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t85_panel as T85  # noqa: E402  (make_case: the T85 patch case file, unchanged)

OUT = REPO / "logs/l5_twoway/t89"
BASE = Path(os.environ.get("SCRATCH", "")) / "l5_twoway/t51/n20_sv_tight60_kgu_false-11786724/case/solid.yaml"
ETA_LO = 0.72


class StopAfterClean(Exception):
    """Raised by the wrapper once ``clean_source`` has returned: nothing after the first mesher stage runs."""


def jsonable(x):
    if isinstance(x, dict):
        return {str(k): jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return jsonable(x.tolist())
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    if callable(x):
        return f"<callable {getattr(x, '__name__', type(x).__name__)}>"
    return x


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--base-case", type=Path, default=BASE)
    args = ap.parse_args(argv)

    import yaml

    import aeroelast
    from aeroelast.core.mesh.gmsh_blade import gmsh_blade_from_config
    from aeroelast.models.blade.numad.mesh_gen import gmsh_skin as gs

    case = T85.make_case(args.base_case, OUT / "cases" / f"g1_n{args.n}" / "case", args.n, ETA_LO)
    cfg = yaml.safe_load(case.read_text())
    params = cfg["mesh"]["generator"]["params"]
    generator = gmsh_blade_from_config(params["yaml_file"], params, default_skin=params.get("skin_reference", "mid"))
    print(f"mesh configuration: {generator.describe()}", flush=True)
    print(f"aeroelast {aeroelast.__file__}; gmsh_skin {gs.__file__}", flush=True)
    env = {k: v for k, v in os.environ.items() if k.startswith(("V2_BLADE", "GMSH", "MESH"))}
    print(f"env overrides that reach the mesher: {env}", flush=True)

    original = gs.clean_source
    box: dict = {}

    def wrapper(src, h, *a, **kw):
        t0 = time.perf_counter()
        cleaned = original(src, h, *a, **kw)
        box["seconds"] = time.perf_counter() - t0
        tau, mode, size = a[0], a[1], a[2]  # generate_skin_mesh calls clean_source(src, h, tau, mode, size, snap=..., ...)
        box["call"] = {"h": float(h), "tau": float(tau), "mode": mode, "keywords": jsonable({k: v for k, v in kw.items() if k != "size_s"}), "size_chord_at_z95.3_m": float(size(95.3 / src.length)),
                       "size_span_at_z95.3_m": float(kw["size_s"](95.3 / src.length))}
        box["eta0"], box["eta1"], box["L"] = float(src.eta0), float(src.eta1), float(src.length)
        box["lines"] = [ln.name for ln in src.lines]
        box["cleaned"] = cleaned
        raise StopAfterClean

    gs.clean_source = wrapper
    t0 = time.perf_counter()
    try:
        generator._arrays()
    except StopAfterClean:
        pass
    finally:
        gs.clean_source = original
    if "cleaned" not in box:
        raise SystemExit("clean_source was not reached")
    cleaned, L = box.pop("cleaned"), box["L"]
    S = np.asarray(cleaned.stations, float)
    rl = None if cleaned.row_limits is None else np.asarray(cleaned.row_limits, float)
    rep = cleaned.report
    kept = []
    for k in rep["kept"]:
        e = dict(k)
        if rl is not None:
            mid = 0.5 * (S[:-1] + S[1:]) * L
            sel = (mid >= k["s_from_m"] - 1e-9) & (mid <= k["s_to_m"] + 1e-9) & np.isfinite(rl)
            e["row_limit_min_m"] = float(rl[sel].min()) if sel.any() else None
            e["row_limit_max_m"] = float(rl[sel].max()) if sel.any() else None
            e["n_intervals_with_limit"] = int(sel.sum())
        kept.append(e)
    doc = {"n": args.n, "eta_lo": ETA_LO, "describe": generator.describe(), "case_yaml": str(case.relative_to(REPO)), "aeroelast": aeroelast.__file__, "gmsh_skin": gs.__file__, "env_overrides": env,
           "clean_source_call": box["call"], "patch_window_eta": [box["eta0"], box["eta1"]], "span_length_m": L, "source_lines": box["lines"], "clean_seconds": box["seconds"], "stage_seconds": time.perf_counter() - t0,
           "n_stations": int(len(S)), "report": jsonable(rep), "kept_with_row_limits": jsonable(kept),
           "row_limits": None if rl is None else {"finite_min_m": float(rl[np.isfinite(rl)].min()), "finite_max_m": float(rl[np.isfinite(rl)].max()), "n_finite": int(np.isfinite(rl).sum()), "n_intervals": int(len(rl)),
                                                   "per_interval": [{"s_from_m": float(S[j] * L), "s_to_m": float(S[j + 1] * L), "limit_m": float(rl[j])} for j in range(len(rl)) if np.isfinite(rl[j])]}}
    path = OUT / f"g1_n{args.n}.json"
    path.write_text(json.dumps(doc, indent=1) + "\n")
    print(f"N{args.n}: stages run: clean_source only ({doc['clean_seconds']:.2f} s of {doc['stage_seconds']:.1f} s); n_bands_kept {rep['n_bands_kept']}, n_bands_merged {rep['n_bands_merged']}; clean_source call h={box['call']['h']:.5f}")
    for k in kept:
        print("  KEPT", k["lines"], f"s {k['s_from_m']:.3f}-{k['s_to_m']:.3f} m, min_gap {1e3 * k['min_gap_m']:.2f} mm, max_gap {1e3 * k['max_gap_m']:.2f} mm, n_int {k['n_intervals']}, row_limit {k.get('row_limit_min_m')}-{k.get('row_limit_max_m')} m")
    print(f"written {path.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
