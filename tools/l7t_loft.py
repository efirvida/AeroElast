"""T76 / S52: ``tools/l7q_loft.py`` (the L120 solid on the true yaml loft, C3D20R) with the web / adhesive / web-foot variants of ``l7t_scale``.

Same sub-commands and options as l7q_loft (build / run / analyze), plus ``--web-scale f`` (W), ``--web-foot inner|mid`` (W2) and ``--adhesive-scale f`` (A).  The defaults are the identity (the L120 solid,
bitwise the L125 s = 1 regression point).  ``build`` writes ``l7t_cfg.json`` next to the model (and, for W2, the depth fraction of every moved foot node), ``analyze`` adds the same record under ``"l7t"``.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python tools/l7t_loft.py build --web-foot mid --lattice 62:71:22,71:81:20,81:90:22 --qg 0.01 --qt 0.05 --tmax 0.02 --out DIR
    ... run DIR ;  ... analyze DIR --json out.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7q_loft as Lq  # noqa: E402
import l7t_scale as SC  # noqa: E402


def _arg(argv, name):
    return argv[argv.index(name) + 1] if name in argv else None


def main():
    argv = SC.parse_and_strip(sys.argv[1:])
    cmd = argv[0]
    if cmd in ("run", "analyze") and (Path(argv[1]) / "l7t_cfg.json").exists():  # the variant of a built model is the one in its l7t_cfg.json
        c = json.load(open(Path(argv[1]) / "l7t_cfg.json"))
        SC.CFG.update(web=c["web_scale"], adh=c["adhesive_scale"], foot=c["web_foot"])
    SC.install_solid_patch()
    orig_bt = Lq.build_template

    def build_template(R, hs, tmax, web_mode="bonded"):
        T = orig_bt(R, hs, tmax, web_mode)
        if SC.CFG["foot"] == "mid":
            info = SC.apply_mid_foot(T)
            fr = [x[6] for x in info]
            print(f"l7t W2: {len(info)} web grid-line ends moved from the inner level to the level nearest half the skin depth; depth fraction of the moved nodes "
                  f"min {min(fr):.4f} max {max(fr):.4f}; levels (inner -> mid) " + ", ".join(sorted({f'{x[4]}->{x[5]}' for x in info})), flush=True)
        return T

    Lq.build_template = build_template
    print(f"l7t_loft {cmd}: variant {SC.tag()} (web x {SC.CFG['web']:g}, adhesive x {SC.CFG['adh']:g}, web foot {SC.CFG['foot']})", flush=True)
    sys.argv = [sys.argv[0]] + argv
    Lq.main()
    if cmd == "build":
        out = Path(_arg(argv, "--out"))
        extra = {"build_args": argv}
        SC.write_cfg(out / "l7t_cfg.json", extra)
    elif cmd == "analyze":
        js = _arg(argv, "--json") or str(Path(argv[1]) / "result.json")
        d = json.load(open(js))
        d["l7t"] = SC.cfg_record()
        json.dump(d, open(js, "w"), indent=1)


if __name__ == "__main__":
    main()
