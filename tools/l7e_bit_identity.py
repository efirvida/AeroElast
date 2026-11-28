"""S38 refined (L99, T59): the nodal forces of the production coupling mesh before/after a diagnostics-only change.

    scripts/aeroenv.sh env PYTHONPATH=$PWD V2_BLADE_CHORD_DIVISIONS=20 python tools/l7e_bit_identity.py save  <dir>
    scripts/aeroenv.sh env PYTHONPATH=$PWD V2_BLADE_CHORD_DIVISIONS=20 python tools/l7e_bit_identity.py check <dir>

``diff`` builds the coupling mesh ONCE and compares, inside one process, the projector of ``HEAD`` (``git show
HEAD:src/aeroelast/solvers/bem/force_projection.py`` saved to ``<old.py>``, patched into ``fsi_participant``) against the working
tree, plus a second working-tree evaluation (same-process repeatability):

    ... python tools/l7e_bit_identity.py diff <old.py>

``save`` writes the azimuth-mean nodal force array of both realisations (min-norm = production default, wall-flow with the
generator's property map) as ``<dir>/forces_{min_norm,wall_flow}.npy`` (exact float64); ``check`` rebuilds them and prints
``np.array_equal`` per realisation (exit 1 unless both are True).  Mesh: gmsh chord-scaled N20 AR 1 coupling mesh
(``l7a_common.load_coupling``).
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7a_common as c  # noqa: E402


def forces():
    cfg, cmesh, viz, ep = c.load_coupling()
    out = {}
    for tag, props in (("min_norm", None), ("wall_flow", ep)):
        prod = c.make_participant(cfg, cmesh, viz, props)
        out[tag] = c.mean_load(prod)[0]
    return out


def differential(old_path):
    import importlib.util

    from aeroelast.solvers.bem import fsi_participant as fp

    spec = importlib.util.spec_from_file_location("force_projection_head", old_path)
    old = importlib.util.module_from_spec(spec)
    sys.modules["force_projection_head"] = old
    spec.loader.exec_module(old)
    new_cls = fp.ForceProjector
    assert old.ForceProjector is not new_cls
    cfg, cmesh, viz, ep = c.load_coupling()
    ok = True
    for tag, props in (("min_norm", None), ("wall_flow", ep)):
        out = {}
        for name, cls in (("head", old.ForceProjector), ("new", new_cls), ("new_again", new_cls)):
            fp.ForceProjector = cls
            out[name] = c.mean_load(c.make_participant(cfg, cmesh, viz, props))[0]
        fp.ForceProjector = new_cls
        same = bool(np.array_equal(out["head"], out["new"]))
        again = bool(np.array_equal(out["new"], out["new_again"]))
        ok &= same
        print(f"{tag}: np.array_equal(HEAD, working tree) = {same}; repeat (working tree twice) = {again}; shape "
              f"{out['new'].shape}; max|HEAD - new| = {float(np.max(np.abs(out['head'] - out['new']))):.3e}")
    return 0 if ok else 1


def main(mode, folder):
    if mode == "diff":
        return differential(folder)
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    now = forces()
    ok = True
    for tag, f in now.items():
        path = folder / f"forces_{tag}.npy"
        if mode == "save":
            np.save(path, f)
            print(f"saved {path} shape {f.shape} sum {f.sum(0)}")
        else:
            ref = np.load(path)
            same = bool(np.array_equal(ref, f))
            ok &= same
            print(f"{tag}: np.array_equal(before, after) = {same}  (shape {f.shape}, max|d| = "
                  f"{float(np.max(np.abs(ref - f))):.3e})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
