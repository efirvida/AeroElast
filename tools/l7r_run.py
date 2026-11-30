"""L3 v2 closure S50 (T74): the S35 production one-way rated run (``tools/l7a_run.py``) at a chosen gmsh chord division N.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python -u tools/l7r_run.py <N> {base,V1} logs/l3v2/p7r74/<file>.json [--bd]

Identical to ``tools/l7a_run.py`` (same ``main``, same analysis, same output schema) except that the shell mesh AND the
production coupling mesh are built at chord division N (``l7a_run`` forces N = 20): the config builds its own coupling
mesh, which must be a vertex subset of the shell mesh (``l7a_common.coupling_index`` raises otherwise), as in
``tools/l7n_shell.py``.  The mesh identity (with the cache key) is printed by ``l7a_run.main`` and kept in the JSON.
"""

from __future__ import annotations

import os
import sys

N = int(sys.argv.pop(1))
import l7a_run as R  # noqa: E402  (forces V2_BLADE_CHORD_DIVISIONS=20 at import; overridden below)

os.environ["V2_BLADE_CHORD_DIVISIONS"] = str(N)
c = R.c
c.CHORD_DIVISIONS = float(N)


def load_coupling():
    from aeroelast.cli.run_bem_fsi import _build_mesh

    cfg = c.bp.production_cfg()
    cfg["mesh"]["generator"]["params"]["chord_divisions"] = N  # the config builds its own coupling mesh: same N as the shell
    cmesh, viz, ep = _build_mesh(cfg, c.bp.FLUID_YAML)
    return cfg, cmesh, viz, ep


c.load_coupling = load_coupling

if __name__ == "__main__":
    import aeroelast

    print(f"aeroelast.__file__ = {aeroelast.__file__}; chord_divisions N = {N}", flush=True)
    R.main()
