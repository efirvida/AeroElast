"""Coupled runs with `box_cut` (odd/tasks/box-twist-read.md): the two `box_cut` cases, built from the committed T126 ``cut`` cases by one exact line replacement.

    boxcut_n20 : cases/l5_twoway_rated/t126_cut_n20 with ``twist_estimator: flat_cut`` -> ``twist_estimator: box_cut``
    boxcut_n30 : cases/l5_twoway_rated/t126_cut_n30 with the same replacement

The line must match exactly once or the build is refused.  ``check`` compares a run's own case copy with the L5 production case (the ``case/`` of run
11790528) and with the recorded diff (the job's exit 6).  Standard library only, so that the job runs it with ``python -I`` from the frozen snapshot.

    scripts/aeroenv.sh python -I tools/l5tw_boxcut_cases.py build
    scripts/aeroenv.sh python -I tools/l5tw_boxcut_cases.py check --case RUN/case --expected FILE [--maxt 0.4]
"""

from __future__ import annotations

import argparse
import difflib
import os
import shutil
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRATCH = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
REF_CASE = SCRATCH / "l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528/case"
CASES = {"boxcut_n20": "t126_cut_n20", "boxcut_n30": "t126_cut_n30", "boxheld_n20": "t126_cut_n20"}
FILES = ("fluid.yaml", "solid.yaml", "precice-config.xml")
OLD = "  twist_estimator: flat_cut       # T126 (L275): opt-in, the section rotation on the flat cut of the skin at the strip centre"
NEW = "  twist_estimator: box_cut       # the flat cut between the outer web junctions, continued to the tip section (odd/tasks/box-twist-read.md)"
HELD = "  twist_estimator: box_cut_held  # as box_cut up to the last box section; its rotation is kept from there to the tip (study variant)"
MAXT = '<max-time value="60" />'


def build(base: Path, out: Path, new: str = NEW) -> Path:
    """Copy ``base`` to ``out`` and replace the one line ``OLD`` of fluid.yaml by ``new``."""
    out.mkdir(parents=True, exist_ok=True)
    for f in FILES:
        shutil.copyfile(base / f, out / f)
    lines = (base / "fluid.yaml").read_text().split("\n")
    idx = [i for i, ln in enumerate(lines) if ln == OLD]
    if len(idx) != 1:
        raise ValueError(
            f"{base}/fluid.yaml: the line {OLD!r} must match exactly once, found {len(idx)}"
        )
    lines[idx[0]] = new
    (out / "fluid.yaml").write_text("\n".join(lines))
    return out


def case_diff(ref: Path, case: Path, files=FILES) -> str:
    """Unified diff (no context) over ``files``; the empty string when they are equal."""
    parts: list[str] = []
    for f in files:
        a, b = (ref / f).read_text().split("\n"), (case / f).read_text().split("\n")
        parts.extend(
            difflib.unified_diff(a, b, fromfile=f"ref/{f}", tofile=f"case/{f}", lineterm="", n=0)
        )
    return "".join(p + "\n" for p in parts)


def check(ref: Path, case: Path, expected: str, maxt: str | None = None) -> bool:
    """The case differs from ``ref`` by exactly ``expected``; with ``maxt`` (smoke) its precice-config.xml is the reference's with that one max-time."""
    xml = (ref / "precice-config.xml").read_text()
    if maxt is not None:
        if xml.count(MAXT) != 1:
            return False
        xml = xml.replace(MAXT, MAXT.replace("60", maxt))
    return (
        case_diff(ref, case, ("fluid.yaml", "solid.yaml")) == expected
        and (case / "precice-config.xml").read_text() == xml
    )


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
        print(
            f"case differs from the production case by exactly the lines of {a.expected.name}{'' if a.maxt is None else ' + max-time ' + a.maxt}: {ok}"
        )
        return 0 if ok else 6
    for name, base in CASES.items():
        out = build(REPO / "cases/l5_twoway_rated" / base, REPO / f"cases/l5_twoway_rated/{name}", HELD if name.startswith("boxheld") else NEW)
        text = case_diff(a.ref, out)
        (REPO / "logs/l5_twoway/boxcut").mkdir(parents=True, exist_ok=True)
        (REPO / f"logs/l5_twoway/boxcut/expected_case_diff_{name}.txt").write_text(text)
        print(f"== {name}\n{text}", end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
