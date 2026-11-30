"""T76 / S52: ``tools/l7q_shellcomp.py`` (L120 shell compliance blocks at the stations of the solid windows, gmsh chord-scaled mid-surface at chord division N, K0 only) with the web laminates
rewritten by ``l7t_scale`` (variant W: every ply modulus of the web layups x ``--web-scale``).  Without the option it is the L120 call unchanged (bitwise the L125 s = 1 shell).  The shell has no TE
adhesive laminate and its web already ends at the skin mid-surface, so the A and W2 variants have no shell counterpart (their shell is the baseline shell).

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python -u tools/l7t_shellcomp.py [--web-scale 1e-3] <N> <out.json>

The scaled mesh keeps the node arrays of the cached mesh (same cache entry, same topology, same N); the printed ``scaled_key`` is the cached key + ``-l7t-W<f>``.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l7t_scale as SC  # noqa: E402


def main():
    argv = SC.parse_and_strip(sys.argv[1:])
    import l7q_shellcomp as Q  # noqa: E402  (sets V2_BLADE_MESHER, imports l7k_shell: V2_BLADE_CHORD_DIVISIONS=20 is overridden by the explicit N of build_v2_blade)

    state = SC.install_shell_patch()
    print(f"l7t_shellcomp: variant {SC.tag()} (web x {SC.CFG['web']:g})", flush=True)
    sys.argv = [sys.argv[0]] + argv
    Q.main()
    out = Path(argv[1])
    d = json.load(open(out))
    d["l7t"] = {**SC.cfg_record(), "raw_reports": state["reports"]}
    json.dump(d, open(out, "w"))
    for r in state["reports"]:
        print("l7t raw report:", json.dumps(r), flush=True)


if __name__ == "__main__":
    main()
