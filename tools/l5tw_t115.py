"""L5 two-way T115 (odd/tasks/l5-two-way.md S5 S6 S12; pre-set ``logs/l5_twoway/t115/README.md``, sha256 in ``preset_sha256.txt``): the DRIVERS of the unit (frozen when the jobs are submitted: every job checks the tool
manifest and the pre-set hash).  The builders are T113's (``tools/l5tw_t113.py``: the prism families, the legacy band floor, the provenance) and the shell driver is T112's (``cmd_shell``, now with the normwise backward
error of the stored solution and an explicit load field); this file only gives them T115's pre-set check, scratch root and products.  The gates and the tables are in ``tools/l5tw_t115_read.py``.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t115.py prism-one --family F40x --eta 0.4 --out <json>                          # one free N40 prism (T100's arrays + sweep through T113's family_builder)
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t115.py shell --n 20|30|40 --op K|Keff --kind run|t14 [--means <npz>] --out <json> --fields <npz>
    scripts/aeroenv.sh python tools/l5tw_t115.py manifest --out <json>                                                                          # sha256 / git state of every tool file the drivers import
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import sys
from pathlib import Path

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
import l5tw_t113 as B  # noqa: E402

T115 = REPO / "logs/l5_twoway/t115"
WORK_ROOT = "l5_twoway/t115"  # under $SCRATCH


def check_preset() -> str:
    """README.md and every ``README_addendum*.md`` of T115 must match their recorded hashes (exit 3 otherwise); returns the README's hash."""
    pairs = [(T115 / "README.md", T115 / "preset_sha256.txt")]
    pairs += [(p, T115 / f"addendum{p.stem.split('addendum')[-1]}_sha256.txt") for p in sorted(T115.glob("README_addendum*.md"))]
    for doc, h in pairs:
        if not doc.exists() or not h.exists() or hashlib.sha256(doc.read_bytes()).hexdigest() != h.read_text().split()[0]:
            print(f"{doc.name} of T115 is missing or does not match its hash: refusing to run", file=sys.stderr)
            raise SystemExit(3)
    return hashlib.sha256(pairs[0][0].read_bytes()).hexdigest()


@contextlib.contextmanager
def t115_builders():
    """T113's drivers with T115's pre-set check and scratch root for the duration of the block (restored afterwards)."""
    saved = (B.check_preset, B.WORK_ROOT)
    B.check_preset, B.WORK_ROOT = check_preset, WORK_ROOT
    try:
        yield
    finally:
        B.check_preset, B.WORK_ROOT = saved


def cmd_prism_one(a) -> int:
    """One free prism of a family (T113's ``cmd_prism_one``) under T115's pre-set; ``--out`` is the json."""
    with t115_builders():
        return B.cmd_prism_one(a)


def cmd_shell(a) -> int:
    """T112's shell driver (the field stored, the normwise backward error measured, the load field ``--means`` when named) under T115's pre-set; the provenance of the process is appended to the json."""
    import l5tw_t112 as T112

    a.preset_fn = check_preset
    rc = T112.cmd_shell(a)
    doc = json.loads(a.out.read_text())
    doc["t115"] = {"T115_tool_sha256": B.sha256_of(Path(__file__)), "provenance": B.provenance()}
    a.out.write_text(json.dumps(doc) + "\n")
    return rc


def cmd_manifest(a) -> int:
    """T113's manifest with this unit's tool files imported as well."""
    sys.path.insert(0, str(REPO))
    import l5tw_t115_read  # noqa: F401, PLC0415

    return B.cmd_manifest(a)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("prism-one")
    s.add_argument("--family", choices=sorted(B.FAMILIES), required=True)
    s.add_argument("--eta", type=float, required=True)
    s.add_argument("--floor", choices=("auto", "force", "off"), default="auto")
    s.add_argument("--out", type=Path, required=True)
    s.set_defaults(fn=cmd_prism_one)
    s = sub.add_parser("shell")
    s.add_argument("--n", type=int, choices=(20, 30, 40), required=True)
    s.add_argument("--op", choices=("K", "Keff"), required=True)
    s.add_argument("--kind", choices=("run", "t14"), required=True)
    s.add_argument("--means", type=Path, default=None, help="the nodal load field (a means.npz of a run, or the T35 common-strip proxy fields); default the stored means of the run of this N (N20 / N30)")
    s.add_argument("--out", type=Path, required=True)
    s.add_argument("--fields", type=Path, required=True)
    s.add_argument("--smoke", action="store_true")
    s.set_defaults(fn=cmd_shell)
    s = sub.add_parser("manifest")
    s.add_argument("--out", type=Path, required=True)
    s.set_defaults(fn=cmd_manifest)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
