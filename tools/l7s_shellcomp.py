"""T75 / S51: ``tools/l7q_shellcomp.py`` (L120 shell compliance blocks at the stations of the solid windows, gmsh chord-scaled mid-surface at chord division N, K0 only)
on the raw mesh arrays rewritten with the thickness scale of ``l7s_scale`` (ply thickness x s, E1, E2, G12 / s, per-element mid-surface offset x laminate thickness ratio).

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python -u tools/l7s_shellcomp.py --scale 0.25 [--scale-mode all|caps] <N> <out.json>

The scaled mesh keeps the OML nodes of the cached mesh (same cache entry, same topology, same N); the printed ``scaled_key`` is the cached key + ``-l7s-<tag>``.  The identity
report (s = 1: arrays untouched; s < 1: max relative deviation of the laminate membrane matrix A, ratios of D and of the transverse shear rigidity, check of the offset = -h/2 rule)
is added to the output json under ``"l7s"`` and printed.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l7s_scale as SC  # noqa: E402


def main():
    argv = SC.parse_and_strip(sys.argv[1:])
    import l7q_shellcomp as Q  # noqa: E402  (sets V2_BLADE_MESHER, imports l7k_shell: V2_BLADE_CHORD_DIVISIONS=20 is overridden by the explicit N of build_v2_blade)

    state = SC.install_shell_patch()
    print(f"l7s_shellcomp: scale s={SC.CFG['s']:g} mode={SC.CFG['mode']} tag={SC.tag()}", flush=True)
    sys.argv = [sys.argv[0]] + argv
    Q.main()
    out = Path(argv[1])
    d = json.load(open(out))
    d["l7s"] = {**SC.cfg_record(), "raw_reports": state["reports"]}
    json.dump(d, open(out, "w"))
    for r in state["reports"]:
        print("l7s raw report:", json.dumps(r), flush=True)


if __name__ == "__main__":
    main()
