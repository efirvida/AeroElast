"""L5 T126 (odd/tasks/l5-two-way.md L275): the four coupled cases, built from the L5 production case (the ``case/`` of run 11790528, T64) by exact-line edits.

    ring_n20 : the production case, byte for byte
    ring_n30 : ``chord_divisions: 20`` -> ``30`` in fluid.yaml and solid.yaml (the T69 / T118 lines)
    cut_n20  : ring_n20 + one line ``twist_estimator: flat_cut`` under ``bem:`` of fluid.yaml
    cut_n30  : ring_n30 + the same line

Every edit matches exactly one line of the reference or the build is refused.  ``check`` compares a run's own case copy with the reference and with the recorded diff (the job's exit 6).  Standard library only.

    scripts/aeroenv.sh python -I tools/l5tw_t126_cases.py build                                                  # the four cases and logs/l5_twoway/t126/expected_case_diff_<case>.txt
    scripts/aeroenv.sh python -I tools/l5tw_t126_cases.py check --case RUN/case --expected FILE [--maxt 0.4]     # 0 = exactly the recorded lines; 6 otherwise
"""

from __future__ import annotations

import argparse
import difflib
import os
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRATCH = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
REF_CASE = SCRATCH / "l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528/case"
CASES = {"ring_n20": (20, "ring"), "ring_n30": (30, "ring"), "cut_n20": (20, "flat_cut"), "cut_n30": (30, "flat_cut")}
FILES = ("fluid.yaml", "solid.yaml", "precice-config.xml")
_TAIL = "         # gmsh chord-scaled, span AR 1 (L7: N20 converged for flap/edge/W, N30 = mesh band)"
CHORD = {"fluid.yaml": ("      chord_divisions: 20" + _TAIL, "      chord_divisions: 30" + _TAIL), "solid.yaml": ("      chord_divisions: 20", "      chord_divisions: 30")}
AFTER = "  deformed_twist: true            # two-way: BEM twist = reference twist + shell section rotation (production estimator, skin wall-length weights)"
KEY = "  twist_estimator: flat_cut       # T126 (L275): opt-in, the section rotation on the flat cut of the skin at the strip centre"
MAXT = '<max-time value="60" />'


def _once(lines: list[str], old: str, name: str) -> int:
    idx = [i for i, ln in enumerate(lines) if ln == old]
    if len(idx) != 1:
        raise ValueError(f"{name}: the line {old!r} must match exactly once in the reference, found {len(idx)}")
    return idx[0]


def build(ref: Path, name: str, out: Path) -> Path:
    n, estimator = CASES[name]
    out.mkdir(parents=True, exist_ok=True)
    for f in FILES:
        shutil.copyfile(ref / f, out / f)
    for f in ("fluid.yaml", "solid.yaml"):
        lines = (ref / f).read_text().split("\n")
        if n == 30:
            old, new = CHORD[f]
            lines[_once(lines, old, f)] = new
        if estimator == "flat_cut" and f == "fluid.yaml":
            lines.insert(_once(lines, AFTER, f) + 1, KEY)
        (out / f).write_text("\n".join(lines))
    return out


def case_diff(ref: Path, case: Path, files=FILES) -> str:
    """Unified diff (no context) over ``files``; the empty string when they are equal."""
    parts: list[str] = []
    for f in files:
        a, b = (ref / f).read_text().split("\n"), (case / f).read_text().split("\n")
        parts.extend(difflib.unified_diff(a, b, fromfile=f"ref/{f}", tofile=f"case/{f}", lineterm="", n=0))
    return "".join(p + "\n" for p in parts)


def check(ref: Path, case: Path, expected: str, maxt: str | None = None) -> bool:
    """The case differs from ``ref`` by exactly ``expected``; with ``maxt`` (smoke) its precice-config.xml is the reference's with that one max-time."""
    xml = (ref / "precice-config.xml").read_text()
    if maxt is not None:
        if xml.count(MAXT) != 1:
            return False
        xml = xml.replace(MAXT, MAXT.replace("60", maxt))
    return case_diff(ref, case, ("fluid.yaml", "solid.yaml")) == expected and (case / "precice-config.xml").read_text() == xml


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--ref", type=Path, default=REF_CASE)
    c = sub.add_parser("check")
    c.add_argument("--ref", type=Path, default=REF_CASE)
    c.add_argument("--case", type=Path, required=True)
    c.add_argument("--expected", type=Path, required=True)
    c.add_argument("--maxt", default=None)
    a = ap.parse_args(argv)
    if a.cmd == "check":
        ok = check(a.ref, a.case, a.expected.read_text(), a.maxt)
        print(case_diff(a.ref, a.case), end="")
        print(f"case differs from the production case by exactly the lines of {a.expected.name}{'' if a.maxt is None else ' + max-time ' + a.maxt}: {ok}")
        return 0 if ok else 6
    for name in CASES:
        out = build(a.ref, name, REPO / f"cases/l5_twoway_rated/t126_{name}")
        text = case_diff(a.ref, out)
        (REPO / f"logs/l5_twoway/t126/expected_case_diff_{name}.txt").write_text(text)
        print(f"== {name}\n{text}", end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
