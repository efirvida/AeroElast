"""L5 two-way T125 (odd/tasks/l5-two-way.md L272; pre-set ``logs/l5_twoway/t125/README.md``): T119's static mesh convergence study repeated on the corrected mesher (f7f18809), with T123's loads, reads and rule.

T119 / T120 / T122 / T123 functions are imported, never edited; nothing under ``src/`` changes and the quality gate stays on.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t125.py solve --mesh N20_S20 --state new [--smoke]      # L0 / L1 under K and K_eff, inertia of both, fields, geometry and production rings stored
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t125.py eig   --mesh N20_S20                            # lowest pairs of K_eff x = mu K x (T123's driver, this unit's folder)
    python tools/l5tw_t125.py overlay --dir $SCRATCH/tmp/t125/prefix                                                     # the repository with the pre-fix mesher, for the control
    PYTHONPATH=<overlay>:<overlay>/src ... python -u <overlay>/tools/l5tw_t125.py solve --mesh N20_S20 --state prefix    # the control: the same chain on the pre-fix mesher
The tables and the words are made by ``tools/l5tw_t125_read.py``.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
import time
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(REPO))

OUT = REPO / "logs/l5_twoway/t125"
MESHER = "src/aeroelast/models/blade/numad/mesh_gen/gmsh_skin.py"
SHA = {"new": "319844a828369914578cd760e3baad4d05f6f6e0cf3d261596829ebdf63c548c",  # f7f18809, rule U
       "prefix": "ee3b527a34a8cd8a33ec30535b13e7faf467905da5061ad756b733e92fce7633"}  # 2280cdc9
LOADS = ("L0", "L1")
MODES_ON = ("N20_S20", "N30_S30", "N40_S30")


def sha(p) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def mesher_state(digest: str) -> str:
    for k, v in SHA.items():
        if v == digest:
            return k
    raise SystemExit(f"the mesher's bytes ({digest[:12]}) are neither the corrected nor the pre-fix ones: refusing to run")


def pack(name: str, lists) -> dict:
    """T120's storage of a list of node lists."""
    return {f"{name}_nodes": np.concatenate(lists), f"{name}_len": np.array([len(v) for v in lists])}


def make_overlay(repo: Path, dst: Path, mesher: Path) -> None:
    """``dst`` = the repository with another ``gmsh_skin.py``: real copies of the code that locates the repository from its own path (``src/aeroelast``, ``tests/support``, ``tools/*.py``), links for everything else.
    ``src/_aeroelast`` is left out on purpose (it would shadow the installed extension)."""
    skip = shutil.ignore_patterns("__pycache__")
    (dst / "tests").mkdir(parents=True)
    (dst / "tools").mkdir()
    shutil.copytree(repo / "src/aeroelast", dst / "src/aeroelast", ignore=skip)
    shutil.copytree(repo / "tests/support", dst / "tests/support", ignore=skip)
    shutil.copy2(mesher, dst / MESHER)
    for p in (repo / "tools").iterdir():
        if p.suffix == ".py":
            shutil.copy2(p, dst / "tools" / p.name)
        elif p.name != "__pycache__":
            (dst / "tools" / p.name).symlink_to(p)
    for top, own in ((repo, {"src", "tests", "tools", ".git", ".venv"}), (repo / "tests", {"support", "__pycache__"})):
        for p in top.iterdir():
            if p.name not in own:
                (dst / p.relative_to(repo)).symlink_to(p)


def run_state(asked: str) -> dict:
    """The mesher this process really imports, and the one the mesh cache key is made of, must both be the one asked for."""
    import aeroelast.models.blade.numad.mesh_gen.gmsh_skin as G
    import tests.support.v2_blade as V

    used, keyed = sha(G.__file__), sha(V.MESH_GEN_DIR / "gmsh_skin.py")
    if mesher_state(used) != asked or keyed != used:
        raise SystemExit(f"asked for the {asked!r} mesher; imported {G.__file__} ({used[:12]}), cache key from {V.MESH_GEN_DIR} ({keyed[:12]})")
    return {"state": asked, "mesher_file": str(G.__file__), "mesher_sha256": used, "cache_dir": str(V.cache_dir())}


def export_rings(prod, path: Path) -> None:
    """T120's ring file (``cmd_rings``) from a participant that already exists: strip rings and boxes, every physical ring and its box.  Changes the participant: call it after the last read."""
    from aeroelast.solvers.bem.force_projection import physical_ring_labels

    box = lambda bs: [np.zeros(0, np.intp) if b is None else np.asarray(b) for b in bs]  # noqa: E731
    labels = physical_ring_labels(prod._mesh, prod._mesh_span, prod._projector._ring_gap_tolerance)
    strip, strip_box = [np.asarray(r, dtype=np.intp) for r in prod._strip_ring_indices], box(prod._strip_box_indices)
    rings = sorted((np.flatnonzero(labels == lab) for lab in np.unique(labels)), key=lambda g: float(prod._mesh_span[g].mean()))
    rings = [g for g in rings if len(g) >= 3]
    prod._strip_ring_indices = rings
    prod._init_twist_estimator()
    np.savez_compressed(path, X=prod._ref_coords, span=prod._span_dir, ref_r=prod._ref_r, skin_edges=prod._skin_edges, **pack("strip_ring", strip), **pack("strip_box", strip_box), **pack("ring", rings), **pack("ring_box", box(prod._strip_box_indices)))


def cmd_solve(a) -> int:
    import l5tw_t36_te_mode as T36M
    import l5tw_t98_core as C98
    import l5tw_t112 as T112
    import l5tw_t122 as T122
    import l5tw_t123 as T

    T.OUT = OUT
    preset, t0 = T.check_preset(), time.time()
    say = T.say_from(t0)
    state = run_state(a.state)
    out = OUT / ("smoke" if a.smoke else "") / ("control" if a.state == "prefix" else "")
    (out / "fields").mkdir(parents=True, exist_ok=True)
    D, _spec, cx = T122.context(a.mesh, 2)
    f3 = D.common_load(cx)
    lrep = D.load_report(cx, f3, a.mesh)
    geo = T122.geometry(cx)
    loads, info = T.make_loads(cx, geo, f3, list(LOADS))
    say(f"{a.mesh} {a.state}: {len(cx.Xc)} nodes, {cx.n_dof} dofs; box fallback strips {cx.box_fallback}; force {f3.sum(0).tolist()}; L1 {info['L1']}")
    np.savez_compressed(out / "fields" / f"geo_{a.mesh}_base.npz", X=cx.Xc, sup=cx.sup, span=cx.span, ref_r=cx.ref_r, **{f"f_{k}": x for k, x in loads.items()}, **geo)
    K, Ke, free, f_cf = T122.operators(cx)
    for op, A in (("K", K), ("Keff", Ke)):
        s = T122.ZeroSolver() if a.smoke else C98.FactoredSolver(cx.asm, A, free)
        docs = []
        for name, fl in loads.items():
            f = cx.dof(fl) + (f_cf if op == "Keff" else 0.0)
            u = s.solve(f)
            u6 = u.reshape(-1, cx.dpn)
            rec = cx.read(u6[:, :3], f, u)
            tag = f"{a.mesh}_base_{name}_{op}"
            np.savez_compressed(out / "fields" / f"u6_{tag}.npz", u6=u6)
            docs.append((tag, {"mesh": a.mesh, "variant": "base", "load": name, "op": op, "smoke": a.smoke, **state, "preset_sha256": preset, "tool_sha256": {**T.tool_hashes(), "tools/l5tw_t125.py": sha(__file__)}, "aeroelast": sys.modules["aeroelast"].__file__, "job": os.environ.get("SLURM_JOB_ID"),
                               "n_nodes": len(cx.Xc), "n_free": len(free), "load_report": lrep, "load_info": info.get(name), "backward_error": None if a.smoke else T112.backward_error(A, free, u, f), "ref_r": cx.ref_r.tolist(), "box_fallback_strips": list(cx.box_fallback),
                               "ring_strip_deg": rec["ring_strip_deg"], "box_strip_deg": rec["box_strip_deg"], "summary": D.twist_summary(cx.ref_r, rec["ring_strip_deg"], rec["box_strip_deg"]), "tip_flap_m": rec["tip_flap"], "tip_edge_m": rec["tip_edge"], "work_J": rec["work_J"],
                               "rotations": D.rotation_stats(u6, cx.Xb[:, 2], cx.sup), "centrifugal_resultant_N": f_cf.reshape(-1, cx.dpn)[:, :3].sum(0).tolist() if op == "Keff" else None, "v2_info": dict(cx.mesh.v2_info)}))
        del s
        neg = None if a.smoke else T36M.Solver(cx.asm, A, free).negative_pivots  # LDL^T of the same free block: the number of negative eigenvalues
        for tag, doc in docs:
            doc |= {"negative_pivots": neg, "elapsed_s": time.time() - t0}
            (out / f"solve_{tag}.json").write_text(json.dumps(doc, default=str) + "\n")
            say(f"saved {tag}: ring {[round(x, 4) for x in doc['summary']['ring_increment_at'].values()]} negative pivots {neg}")
    export_rings(cx.prod, out / "fields" / f"rings_{a.mesh}.npz")
    say("rings stored")
    return 0


def cmd_eig(a) -> int:
    import l5tw_t123 as T

    run_state("new")
    T.OUT = OUT
    (OUT / "fields").mkdir(parents=True, exist_ok=True)
    return T.cmd_eig(argparse.Namespace(mesh=a.mesh, variant="base", aero=False, nev=a.nev))


def cmd_overlay(a) -> int:
    make_overlay(REPO, a.dir, REPO / "logs/l5_twoway/t124/gmsh_skin_before.py.txt")
    print(a.dir, mesher_state(sha(a.dir / MESHER)))
    return 0


def main(argv=None) -> int:
    from l5tw_t123 import MESHES

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("solve")
    s.add_argument("--mesh", choices=MESHES, required=True)
    s.add_argument("--state", choices=sorted(SHA), default="new")
    s.add_argument("--smoke", action="store_true")
    s.set_defaults(fn=cmd_solve)
    s = sub.add_parser("eig")
    s.add_argument("--mesh", choices=MODES_ON, required=True)
    s.add_argument("--nev", type=int, default=24)
    s.set_defaults(fn=cmd_eig)
    s = sub.add_parser("overlay")
    s.add_argument("--dir", type=Path, required=True)
    s.set_defaults(fn=cmd_overlay)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
