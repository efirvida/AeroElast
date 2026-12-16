"""L5 T62 (odd/tasks/l5-two-way.md S5 S11): census of the ``NaNs at k/53: lo phi_star hi`` lines CCBlade prints when a strip's ``Np`` is NaN after the root search, and of the zeroed-strip fingerprint in the per-window
``bem_fsi_results/<t>/bem_sectional.csv`` of the run.

    scripts/aeroenv.sh python tools/l5tw_t62_census.py --run $SCRATCH/l5_twoway/t59/n20_sv_tight60_follow_kgu_false-11789095 --out logs/l5_twoway/t62/census_t59.json --npz logs/l5_twoway/t62/census_t59.npz

Method and the pre-set reading: ``logs/l5_twoway/t62/README.md`` sections 0-1 (written BEFORE this tool ran).  CCBlade prints through ``print`` (``ccblade.py:1028``): the lines carry no time and, in the production logs, sit after the last
timestamped line; the time resolution therefore comes from the per-window sectional tables (the window's final ``BEMResult``: ``a, ap, Np, Tp, alpha`` exactly zero is what the NaN branch of CCBlade writes).
The helpers are pure (``tools/tests/test_l5tw_t62_census.py``); nothing in ``src/`` is touched.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np

NAN_RE = re.compile(r"^NaNs at (\d+)/(\d+): (\S+) (\S+) (\S+)\s*$")
TIMESTAMP_RE = re.compile(r"^\d\d:\d\d:\d\d ")
ZERO_COLS = ("Np[N/m]", "Tp[N/m]", "alpha[deg]", "a", "ap")  # the five fields the NaN branch of CCBlade zeroes
START_END, READ_START, READ_END = 20.0, 54.0, 60.0
CLASSES = ("startup", "settled", "read", "out", "all")


def parse_nan_lines(lines) -> dict:
    """Count the ``NaNs at i/n: lo star hi`` lines per strip and per printed bracket triple; a line that starts with ``NaNs at`` but does not match is counted in ``unparsed``."""
    per_strip: Counter = Counter()
    triples: Counter = Counter()
    n, n_strips, unparsed = 0, None, 0
    for ln in lines:
        if not ln.startswith("NaNs at"):
            continue
        m = NAN_RE.match(ln)
        if m is None:
            unparsed += 1
            continue
        n += 1
        per_strip[int(m.group(1))] += 1
        triples[" ".join(m.group(3, 4, 5))] += 1
        n_strips = int(m.group(2)) if n_strips is None else n_strips
    return {"n_lines": n, "n_strips": n_strips, "per_strip": dict(sorted(per_strip.items())), "triples": dict(triples), "unparsed": unparsed}


def nan_block_position(lines) -> dict:
    """Where the ``NaNs at`` lines sit in the log (1-based line numbers): whether they form ONE contiguous block and whether it follows the last timestamped line (then they carry no time)."""
    pos = [k for k, ln in enumerate(lines, 1) if ln.startswith("NaNs at")]
    stamps = [k for k, ln in enumerate(lines, 1) if TIMESTAMP_RE.match(ln)]
    if not pos:
        return {"first_line": None, "last_line": None, "n_lines": 0, "contiguous": True, "after_last_timestamp": True}
    return {
        "first_line": pos[0],
        "last_line": pos[-1],
        "n_lines": len(pos),
        "contiguous": bool(pos[-1] - pos[0] + 1 == len(pos)),
        "after_last_timestamp": bool(not stamps or pos[0] > stamps[-1]),
    }


def zeroed_mask(table: dict) -> np.ndarray:
    """Rows whose ``Np, Tp, alpha, a, ap`` are ALL exactly zero (the fingerprint of CCBlade's NaN branch)."""
    m = None
    for k in ZERO_COLS:
        z = np.asarray(table[k], float) == 0.0
        m = z if m is None else (m & z)
    return m


def zeroed_with_finite_w(table: dict) -> np.ndarray:
    """The fingerprint rows whose relative speed ``W`` is finite: not the NaN-branch kind.  Observed on the stored tables (T59 window 0.14, strip 52): the NaN branch zeroes ``a, ap, Np, Tp, alpha`` and leaves
    ``cl, cd`` finite (they come from ``__runBEM`` at ``phi_star = 0``) but ``W`` and ``Re`` NaN, so ``W`` is the confirming column; such rows are reported separately and not counted as NaN events."""
    return zeroed_mask(table) & np.isfinite(np.asarray(table["W[m/s]"], float))


def time_class(t: float) -> str:
    """Window end time -> ``startup`` (< 20 s), ``settled`` (20 s .. < 54 s), ``read`` (54 .. 60 s, the T51 read window) or ``out`` (> 60 s)."""
    if t > READ_END + 1e-9:
        return "out"
    if t >= READ_START - 1e-9:
        return "read"
    return "startup" if t < START_END - 1e-9 else "settled"


def census_windows(flags: dict) -> dict:
    """``flags``: window time -> boolean array over the strips.  Per time class: window count, per-strip count, windows with any flagged strip; ``settled`` excludes the read window (own class), ``all`` is every window."""
    n_str = len(next(iter(flags.values()))) if flags else 0
    n_win = dict.fromkeys(CLASSES, 0)
    per_strip = {c: [0] * n_str for c in CLASSES}
    any_win = dict.fromkeys(CLASSES, 0)
    read_hits = []
    for t in sorted(flags):
        f = np.asarray(flags[t], bool)
        for c in (time_class(t), "all"):
            n_win[c] += 1
            per_strip[c] = [x + int(y) for x, y in zip(per_strip[c], f, strict=True)]
            any_win[c] += int(f.any())
        if time_class(t) == "read" and f.any():
            read_hits.append(t)
    return {
        "n_windows": n_win,
        "per_strip": per_strip,
        "windows_with_any": any_win,
        "first_last_read_hit": [read_hits[0], read_hits[-1]] if read_hits else None,
    }


def parse_iterations(text: str) -> list:
    """``precice-Fluid-iterations.log`` -> ``[(window, total_iterations, iterations, convergence), ...]``."""
    out = []
    for ln in text.splitlines():
        p = ln.split()
        if len(p) == 4 and all(re.fullmatch(r"\d+", x) for x in p):
            out.append(tuple(int(x) for x in p))
    return out


def converged_windows(it: list) -> list:
    """Windows whose last iteration is the converged one (``Convergence`` 1)."""
    return [w for (w, _tot, _n, conv) in it if conv == 1]


def evaluation_fraction(n_lines: int, n_iterations: int, calls_per_iteration: int, n_strips: int) -> dict:
    """Fraction of CCBlade evaluations that print: per ``distributedAeroLoads`` call and per strip evaluation."""
    calls = n_iterations * calls_per_iteration
    return {
        "lines_per_iteration": n_lines / n_iterations,
        "per_call": n_lines / calls,
        "per_strip_evaluation": n_lines / (calls * n_strips),
    }


# ------------------------------------------------------------------------------------------------------------
def read_sectional(path: Path) -> dict:
    with open(path) as fh:
        names = fh.readline().strip().split(",")
    data = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    return {k: data[:, i] for i, k in enumerate(names)}


def run(a) -> dict:
    run_dir = Path(a.run)
    log = (run_dir / "fluid.log").read_text(errors="replace").splitlines(keepends=True)
    nan = parse_nan_lines(log)
    pos = nan_block_position(log)
    n_coupling = sum(1 for ln in log if "[BEM-FSI] coupling iter:" in ln)
    it = parse_iterations((run_dir / "precice-Fluid-iterations.log").read_text())
    conv = set(converged_windows(it))
    res_dir = run_dir / "bem_fsi_results"
    times = sorted(float(p.name) for p in res_dir.iterdir() if p.is_dir() and re.fullmatch(r"[0-9.]+", p.name))
    flags, finite_w, tails = {}, [], {k: [] for k in ("Np[N/m]", "Tp[N/m]", "a", "ap", "alpha[deg]", "W[m/s]", "dr[m]")}
    r_tail = None
    for t in times:
        p = res_dir / (f"{t:g}") / "bem_sectional.csv"
        if not p.exists():
            p = next((q for q in res_dir.glob("*") if q.is_dir() and abs(float(q.name) - t) < 1e-9), p) / "bem_sectional.csv"
        tab = read_sectional(p)
        flags[t] = zeroed_mask(tab) & ~zeroed_with_finite_w(tab)
        if zeroed_with_finite_w(tab).any():
            finite_w.append(t)
        for k in tails:
            tails[k].append(tab[k])
        r_tail = tab["r[m]"]
    cen = census_windows(flags)
    n_it = int(a.n_iterations) if a.n_iterations else n_coupling
    out = {
        "run": str(run_dir),
        "log": {"nan": nan, "block": pos, "coupling_iterations_in_log": n_coupling},
        "evaluation_fraction": evaluation_fraction(nan["n_lines"], n_it, 17, nan["n_strips"] or 53) if n_it else None,
        "fluid_iterations": {"windows": len(it), "converged_windows": len(conv), "total_iterations": it[-1][1] if it else None, "last_window_iterations": it[-1][2] if it else None},
        "windows": cen,
        "windows_zeroed_with_finite_w": finite_w,
        "n_sectional_windows": len(times),
    }
    if a.npz:
        np.savez(a.npz, t=np.array(times), r=r_tail, zeroed=np.array([flags[t] for t in times]), **{k.split("[")[0]: np.array(v) for k, v in tails.items()})
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--npz", default="")
    ap.add_argument("--n-iterations", default="", help="coupling iterations; default = the count of 'coupling iter' lines of fluid.log")
    a = ap.parse_args(argv)
    res = run(a)
    Path(a.out).write_text(json.dumps(res, indent=1, default=float))
    w = res["windows"]
    print(f"nan lines {res['log']['nan']['n_lines']} (strips {res['log']['nan']['per_strip']}); contiguous tail block {res['log']['block']}")
    print(f"windows {w['n_windows']}; with any zeroed strip {w['windows_with_any']}; read-window hits {w['first_last_read_hit']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
