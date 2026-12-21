"""sonata-style0-adoption T5: the T71 / T80 BeamDyn harnesses (``tools/l7n_bd.py``, ``tools/l7w_bd.py``, both unmodified) pointed at the station directories of ONE SONATA table.

``tools/l7n_bd.py`` reads the stored style-2 directories through two module attributes (``SONATA_DIR``, ``NOADH_DIR``) at call time; this driver sets them, refuses to run unless the directories build exactly
the table they are declared to be (``sonata_style0_t5.gate_tables``, and for style 0 the T2 read-back of the style stamp), calls the harness' own ``main`` with its own command line, and stamps the output.
Pre-set rules: ``logs/sonata_style0/t5/README.md``.  Run through SLURM (``scripts/slurm/sonata_style0_t5_*.sbatch``), never on the login node.

    scripts/aeroenv.sh env IEA15_DECK_DIR=<tracked deck> PYTHONPATH=$PWD python tools/sonata_style0_t5_bd.py {main|comp|s7} --style {0|2} --work <new dir> --out <new json> [--ntasks N]

    main   ``l7n_bd.py main``  production-load rows, up 0, T71 variants (tip twist / flap / edge)         D21
    comp   ``l7n_bd.py comp``  unit tip loads at z = 117, variants deck / son_full / noadh_full            D23
    s7     ``l7w_bd.py``       S-7 torque +-1000 N m on the N20 shell mesh geometry, T80 variants + 1-D integrals     D22 / D24
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import sonata_style0_t2 as S2  # noqa: E402
import sonata_style0_t5 as T  # noqa: E402

MAIN_VARIANTS = ("deck", "son_full", "son_K", "son_diag", "deck_sonSC", "son_deckSC", "noadh_full", "noadh_K")
COMP_VARIANTS = ("deck", "son_full", "noadh_full")
MESH = 400


def resolve(style: int) -> dict:
    if style == 2:
        s = REPO / "logs/l3v2/p7n71"
        return {"base": s / "sonata", "noadh": s / "sonata_noadh", "table": s / "sections/sonata_yaml.json", "table_noadh": s / "sections/sonata_noadh.json"}
    if style == 0:
        t = REPO / "logs/sonata_style0/t2"
        return {"base": t / "base/r1", "noadh": t / "noadh/r1", "table": t / "products/sonata_style0_base_r1.json", "table_noadh": t / "products/sonata_style0_noadh_r1.json"}
    raise ValueError(f"style {style}: only the adopted 0 and the stored 2 exist")


def gates(style: int) -> dict:
    """The directories of ``style`` build, through the harness' own loader, the stored tables (<= 1e-9 on K and M); for style 0 also the T2 read-back (style 0, variant, mesh 400, yaml sha256, every station ok)."""
    import l7n_bd as N

    r = resolve(style)
    old = (N.SONATA_DIR, N.NOADH_DIR)
    tables = {}
    try:
        T.install(r["base"], r["noadh"])
        for name, table_key in (("base", "table"), ("noadh", "table_noadh")):
            g = T.gate_tables(None if name == "base" else r["noadh"], json.loads(Path(r[table_key]).read_text()))
            if style == 0:
                rb = S2.readback(r[name], style=0, variant=name, mesh=MESH, yaml_sha=S2._sha_yaml(), etas=S2.BASE_ETAS if name == "base" else S2.NOADH_ETAS)
                g["readback_ok"], g["readback_problems"] = rb["ok"], rb["problems"]
            else:
                g["readback_ok"], g["readback_note"] = True, "stored style-2 directories carry no style stamp (T1 predates it): table identity is the gate"
            tables[name] = g
    finally:
        N.SONATA_DIR, N.NOADH_DIR = old
    return {"style": style, "ok": all(g["ok"] and g["readback_ok"] for g in tables.values()), "tables": tables}


def build_argv(mode: str, *, work, out, ntasks: int, variants) -> list[str]:
    """The harness' own command line (``tools/l7n_bd.py main|comp``, ``tools/l7w_bd.py``)."""
    common = ["--work", str(work), "--out", str(out), "--ntasks", str(ntasks)]
    if mode == "main":
        return ["l7n_bd.py", "main", *common, "--ups", "0", "--variants", *(variants or MAIN_VARIANTS)]
    if mode == "comp":
        return ["l7n_bd.py", "comp", *common, "--variants", *(variants or COMP_VARIANTS), "--stations", "117"]
    if mode == "s7":
        return ["l7w_bd.py", *common, *(["--variants", *variants] if variants else [])]
    raise ValueError(mode)


def check_paths(work, out) -> None:
    """Nothing stored is overwritten: the output file must not exist, the run directory must be absent or empty."""
    if Path(out).exists():
        raise FileExistsError(f"{out} exists")
    w = Path(work)
    if w.exists() and any(w.iterdir()):
        raise FileExistsError(f"{w} exists and is not empty")


def check_env(mode: str) -> None:
    """The S-7 harness builds the N20 gmsh chord-scaled shell mesh only for its geometry (rings, tip normal): the configuration is the one of T80 or the run does not start."""
    if mode == "s7":
        want = {"V2_BLADE_CHORD_DIVISIONS": "20", "V2_BLADE_MESHER": "gmsh"}
        bad = {k: os.environ.get(k) for k, v in want.items() if os.environ.get(k) != v}
        if bad:
            raise RuntimeError(f"shell mesh configuration not set as T80 built it ({want}): {bad}")


def _git_head() -> str:
    try:
        return subprocess.run(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()
    except Exception:  # noqa: BLE001
        return "unknown"


def stamp(out, meta: dict) -> None:
    p = Path(out)
    d = json.loads(p.read_text())
    d["t5"] = meta
    p.write_text(json.dumps(d) + "\n")


def run(mode: str, *, style: int, work, out, ntasks: int, variants) -> int:
    check_paths(work, out)
    check_env(mode)
    g = gates(style)
    if not g["ok"]:
        print("GATE FAILED: the directories do not build the declared table; nothing was run\n" + json.dumps(g, indent=1), flush=True)
        return 3
    r = resolve(style)
    T.install(r["base"], r["noadh"])
    argv = build_argv(mode, work=work, out=out, ntasks=ntasks, variants=variants)
    if mode == "s7":
        import l7w_bd as H
    else:
        import l7n_bd as H
    old = sys.argv
    sys.argv = argv
    try:
        H.main()
    finally:
        sys.argv = old
    stamp(out, {"style": style, "mode": mode, "base_dir": str(r["base"]), "noadh_dir": str(r["noadh"]), "table_sha256": {k: S2._sha256(r[k]) for k in ("table", "table_noadh")}, "gates": g,
                "readme_sha256": os.environ.get("T5_README_SHA256", ""), "git_head": _git_head(), "argv": argv, "deck_dir": os.environ.get("IEA15_DECK_DIR", "")})
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", choices=("main", "comp", "s7"))
    ap.add_argument("--style", type=int, required=True, choices=(0, 2))
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--ntasks", type=int, default=12)
    ap.add_argument("--variants", nargs="+")
    a = ap.parse_args(argv)
    return run(a.mode, style=a.style, work=a.work, out=a.out, ntasks=a.ntasks, variants=a.variants)


if __name__ == "__main__":
    raise SystemExit(main())
