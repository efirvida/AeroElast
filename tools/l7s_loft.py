"""T75 / S51: ``tools/l7q_loft.py`` (the L120 solid on the true yaml loft, C3D20R) with the thickness scale of ``l7s_scale`` applied to the yaml layers the loft reads.

Same sub-commands and options as l7q_loft (build / run / analyze), plus ``--scale s`` and ``--scale-mode all|caps`` (before or after the sub-command).  ``l7q_geom.Lev`` is wrapped,
so every level of the loft (template at the reference section z 76 and each lattice level) has the scaled ply thicknesses, web layer thicknesses and materials
(in-plane stiffness / s); the OML, the web chart lines, the cell boundaries, the TE band logic and the adhesive are the l7q ones.  ``build`` writes ``l7s_cfg.json`` next to the model,
``analyze`` adds the same record under ``"l7s"`` in the result json.  s = 1 is the identity (L120 regression point).

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python tools/l7s_loft.py build --scale 0.25 --lattice 62:71:22,71:81:20,81:90:22 --qg 0.01 --qt 0.05 --tmax 0.0075 --out DIR
    ... run DIR ;  ... analyze DIR --json out.json --scale 0.25
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7q_loft as Lq  # noqa: E402
import l7s_scale as SC  # noqa: E402


def _arg(argv, name):
    return argv[argv.index(name) + 1] if name in argv else None


def main():
    argv = SC.parse_and_strip(sys.argv[1:])
    SC.install_solid_patch()
    cmd = argv[0]
    if cmd in ("run", "analyze") and (Path(argv[1]) / "l7s_cfg.json").exists():  # the scale of a built model is the one in its l7s_cfg.json
        c = json.load(open(Path(argv[1]) / "l7s_cfg.json"))
        SC.CFG.update(s=c["s"], mode=c["mode"])
    print(f"l7s_loft {cmd}: scale s={SC.CFG['s']:g} mode={SC.CFG['mode']} tag={SC.tag()} (ply thickness x s; E1, E2, G12 / s; adhesive unscaled)", flush=True)
    sys.argv = [sys.argv[0]] + argv
    Lq.main()
    if cmd == "build":
        out = Path(_arg(argv, "--out"))
        SC.write_cfg(out / "l7s_cfg.json", {"build_args": argv})
    elif cmd == "analyze":
        js = _arg(argv, "--json") or str(Path(argv[1]) / "result.json")
        d = json.load(open(js))
        d["l7s"] = SC.cfg_record()
        json.dump(d, open(js, "w"), indent=1)


if __name__ == "__main__":
    main()
