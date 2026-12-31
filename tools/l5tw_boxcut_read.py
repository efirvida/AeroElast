"""Reading of the coupled runs whose BEM is fed by ``box_cut`` (rule: logs/l5_twoway/boxcut/README.md).

The gates, the row definitions, the references and the classes are those of ``tools/l5tw_t135_read.py``; only the names, the
runs and the estimator lines of the log change. The prediction block of T135 is not used. Products: logs/l5_twoway/boxcut/read/<case>/.

    scripts/aeroenv.sh python tools/l5tw_boxcut_read.py health --case boxcut_n20 --run RUN    # login node; the only door to a run
    sbatch --export=ALL,CASES="boxcut_n20 boxheld_n20" scripts/slurm/l5_boxcut_read.sbatch    # rigid twin, long read, nodal read
    scripts/aeroenv.sh python tools/l5tw_boxcut_read.py table --case boxcut_n20               # login node

Exit codes: 0; 3 a rule file whose hash moved; 6 refused.
"""

import argparse
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_boxcut_cases as cases_tool
import l5tw_t135_read as T135

BASE = T135.REPO / "logs/l5_twoway/boxcut"
ESTIMATOR = {"boxcut_n20": "box_cut", "boxcut_n30": "box_cut", "boxheld_n20": "box_cut_held"}


class Mode(T135.Mode):
    @property
    def base(self) -> Path:
        return BASE / "read" / T135.CASES[0]

    @property
    def task(self) -> str:
        return "BOXCUT"

    @property
    def logs(self) -> Path:
        return BASE


def twin_ok(twin: dict, stand_in: bool) -> bool:
    cfg = twin["bem_cfg"]
    return cfg.get("twist_estimator") == ESTIMATOR[T135.CASES[0]] and not any(cfg.get(k) for k in T135.LOAD_KEYS)


def presets_moved(diagnostic: bool = False) -> list[str]:
    import l5tw_t126_read as R126
    import l5tw_t128_read as R128

    bad = [] if R126.preset_ok(BASE) else ["logs/l5_twoway/boxcut/README.md (rev1)"]
    return bad + ([] if R128.preset_ok() else ["logs/l5_twoway/t128/README.md"])


def bind(case: str, run: Path | None) -> None:
    """Give the T135 reader the names of one run of this study."""
    other = "boxcut_n20" if case.endswith("n30") else "boxcut_n30"
    T135.BASE, T135.CASES, T135.Mode = BASE, (case, other), Mode
    T135.PARTNER = {c: f"cut_{c[-3:]}" for c in (case, other)}
    if run is None:
        run = Path(T135.load(BASE / "read" / case / case / "gates.json")["run"])
    T135.RUNS = {case: run, other: Path("not-read")}
    T135._BOX_LINE = re.compile(r"BEM twist estimator box_cut: (\d+) of (\d+) strips read the box")
    T135._BOX_WARN = re.compile(r"BEM twist estimator box_cut: no box is cut at the centre of strips \[([0-9, ]*)\]")
    T135.twin_keys_ok, T135.predict = twin_ok, lambda *_: None
    T135.presets_moved = presets_moved
    sys.modules["l5tw_t135_cases"] = cases_tool


def table(case: str) -> int:
    import l5tw_t107_read as T107

    mode = Mode(False)
    why = [f"pre-set hash moved: {p}" for p in presets_moved()]
    health, more = T135.health_of(case, mode)
    if why + more:
        return T135.refuse(mode.base, why + more)
    accepted = T135.load(T135.T128 / "result.json")
    rows, checks, twin = T135.load_box(case, health, mode)
    if failed := [f"{case}: check failed: {k}" for k, ok in checks.items() if not ok]:
        return T135.refuse(mode.base, failed, checks)
    box = {case: {(r["id"], r["diagnostic"]): r for r in T107.reread(rows, T135.load(T135.CLOSING))}}
    n = "N" + case[-2:]
    out = [
        {k: r[k] for k in ("id", "diagnostic", "unit", "q0_0R")}
        | {k: r[n][k] for k in ("box", "cut", "box_minus_cut", "class_changed")}
        for r in T135.build_table(box, accepted["rows"], {})
    ]
    twins = T135.R129.twin_beside(twin, T135.load(T135.T128 / f"rigid_n{case[-2:]}.json"))
    same = all(abs(v[2]) <= T107.IDENTITY_RTOL for v in twins["values"].values())
    keep = {k: health[k] for k in ("run", "partner_run", "fallback_strips")}
    T135.write(mode.base / "result.json", {"case": case, **keep, "checks": checks, "rigid_twin_equal_to_T128": same, "rows": out})
    text = [
        f"# {case} beside the accepted table (T128)",
        "",
        f"Rigid twin equal to that of the accepted table: {same}. Strips that read the ring: {health['fallback_strips']}.",
        "",
        "| row | unit | OpenFAST | this run | class | accepted | class | this run - accepted |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in out:
        name = r["id"] + (" diagnostic" if r["diagnostic"] else "")
        b, c = r["box"], r["cut"]
        text.append(
            f"| {name} | {r['unit']} | {r['q0_0R']:.5g} | {b['value']:.5g} | {b['class']} | {c['value']:.5g} | {c['class']} | {r['box_minus_cut']:+.4g} |"
        )
    (mode.base / "table.md").write_text("\n".join(text) + "\n")
    print("\n".join(text))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=("health", "ready", "table"))
    ap.add_argument("--case", required=True, choices=tuple(ESTIMATOR))
    ap.add_argument("--run", type=Path)
    a = ap.parse_args()
    bind(a.case, a.run)
    if a.cmd == "table":
        return table(a.case)
    ns = argparse.Namespace(case=a.case if a.cmd == "health" else [a.case], stand_in=False)
    return T135.cmd_health(ns) if a.cmd == "health" else T135.cmd_ready(ns)


if __name__ == "__main__":
    sys.exit(main())
