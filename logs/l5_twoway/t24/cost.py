"""L5 T24: solver cost of the two twin runs (coupling iterations per window, K_G rebuilds, elapsed) -- stdlib + numpy only.

    python -I logs/l5_twoway/t24/cost.py kgu_true=<run dir> kgu_false=<run dir> [--json out.json]
Reads <run>/precice-Solid-iterations.log (columns TimeWindow TotalIterations Iterations Convergence ...) and <run>/solid.log ("K_G rebuilt at step N" lines of rotor_fsi.rs);
the elapsed time is not in the run directory: it comes from `sacct -j <id> -o Elapsed` (job id = the run directory suffix).
"""
import json, re, subprocess, sys
from pathlib import Path
import numpy as np

def one(run):
    rows = [l.split() for l in (run / "precice-Solid-iterations.log").read_text().splitlines()[1:] if l.strip()]
    a = np.array([[float(x) for x in r[:4]] for r in rows])
    win, it, conv = a[:, 0], a[:, 2], a[:, 3]
    last_rev = win > 6000 - 794  # last whole revolution = 794 windows (52.063-60 s, T23)
    rb = [(int(m.group(1)), m.group(2), m.group(3)) for m in re.finditer(r"K_G rebuilt at step (\d+), .*?K_G\(u\)=(\w+), def_ratio=([\d.e+-]+)", (run / "solid.log").read_text())]
    jid = run.name.rsplit("-", 1)[-1]
    try:
        el = subprocess.run(["sacct", "-j", jid, "-o", "Elapsed,Partition,NodeList", "-X", "-n", "-P"], capture_output=True, text=True, timeout=20).stdout.strip()
    except Exception as e:  # report, do not hide
        el = f"sacct failed: {e}"
    return {"windows": int(win[-1]), "total_iterations": int(a[-1, 1]), "iters_mean": float(it.mean()), "iters_max": int(it.max()), "iters_min": int(it.min()),
            "iters_mean_first_10s": float(it[win <= 1000].mean()), "iters_mean_last_rev": float(it[last_rev].mean()), "iters_max_last_rev": int(it[last_rev].max()),
            "windows_not_converged": int((conv != 1).sum()), "kg_rebuilds": [{"step": s, "kg_u": k, "def_ratio": d} for s, k, d in rb], "sacct": el}

def main():
    out = None
    runs = {}
    args = sys.argv[1:]
    if "--json" in args:
        i = args.index("--json"); out = args[i + 1]; del args[i:i + 2]
    for kv in args:
        k, v = kv.split("=", 1); runs[k] = one(Path(v))
    for k, r in runs.items():
        print(k, json.dumps(r))
    if out:
        Path(out).write_text(json.dumps(runs, indent=1))

main()
