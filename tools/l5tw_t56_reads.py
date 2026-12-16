"""L5 two-way T56 (S5 S15 S16, S8 respected): the 0.95 R reads of the T56 twin fields, through the T53 reads (production machinery of the T51 snapshot; ``tools/l5tw_t53_reads.py`` is reused, not edited).

Fields are the files written by ``tools/l5tw_t56_twin.py`` (``logs/l5_twoway/t56/twin/var_<mesh><set>.npz``), by ``tools/l5tw_t56_ccx.py`` (``ccx_<case>.npz``) and by ``tools/l5tw_t56_nl.py`` (``nl_<case>.npz``) and by ``tools/l5tw_t56_kg.py`` (``kg_<mesh>_s<scale>.npz``): each is
registered as a T33 field named ``t56_<name>`` with the structure file of its mesh (``structure_n20`` / ``structure_n30``), and ``l5tw_t53_reads.build`` reads it.  For a field the ``closure`` block compares the production re-read with the
per-window csv of the strips the field carries; it is the A.2 gate only for ``n20o``.

    scripts/aeroenv.sh env PYTHONPATH=<snap>/src:$PWD python -u tools/l5tw_t56_reads.py --snap <snap> [--fields n20o n20oc ...] [--out-dir logs/l5_twoway/t56/reads]
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t33_twist_diag as T33  # noqa: E402
import l5tw_t53_reads as R53  # noqa: E402

T56 = REPO / "logs/l5_twoway/t56"
FILES = (T56 / "twin", T56 / "ccx", T56 / "nl", T56 / "kg")


def discover() -> dict[str, tuple[str, Path]]:
    """``{name: (mesh, path)}`` of every field file present: ``var_<mesh><set>.npz`` (twin), ``ccx_<mesh>_<case>.npz``, ``nl_<mesh>_<case>.npz``."""
    out = {}
    for d in FILES:
        for p in sorted(d.glob("*.npz")) if d.exists() else []:
            stem = p.stem
            if stem.startswith("var_"):
                name = stem[4:]
                mesh = name[:3]
            elif stem.startswith(("ccx_", "nl_")) or re.match(r"kg_n\d\d_s", stem):
                name = stem
                mesh = stem.split("_")[1]
            else:
                continue
            out[name] = (mesh, p)
    return out


def read_field(name: str, mesh: str, path: Path) -> dict:
    key = f"t56_{name}"
    T33.FIELDS[key] = (mesh, path)
    R53.FIELD_TAGS[key] = key
    return R53.build(key)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--snap", type=Path, required=True)
    ap.add_argument("--fields", nargs="*", default=None, help="names to read (default: every field file present)")
    ap.add_argument("--out-dir", type=Path, default=T56 / "reads")
    ap.add_argument("--skip-existing", action="store_true")
    a = ap.parse_args(argv)
    T33.use_snapshot(a.snap)
    found = discover()
    names = a.fields or sorted(found)
    a.out_dir.mkdir(parents=True, exist_ok=True)
    for name in names:
        if name not in found:
            print(f"{name}: no field file", flush=True)
            continue
        out = a.out_dir / f"reads_{name}.json"
        if a.skip_existing and out.exists():
            continue
        mesh, path = found[name]
        doc = read_field(name, mesh, path)
        doc["field_file"] = str(path)
        doc["aeroelast"] = sys.modules["aeroelast"].__file__
        out.write_text(json.dumps(doc, indent=1) + "\n")
        s = doc["station"]
        print(f"{name:12s} " + "  ".join(f"{k} {s[k]['value']:+.4f}" for k in ("skin_arc", "box", "skin_noTE_arc")) + f"  closure {doc['closure']['reread_minus_csv_station']:+.5f}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
