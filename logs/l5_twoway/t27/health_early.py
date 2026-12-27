"""L5 T26-T28: health of a (possibly still running) two-way run, read only, plus its first-N-windows difference to a reference run.
usage: python -I health_early.py <run> [<ref run>]     (the logs of <run> are only read)
Prints: windows done, non-finite cells (bem_report.csv) and nan/inf lines (solid.log, fluid.log), preCICE iterations per window (mean, max, windows at the
maximum 30 / Convergence flag != 1), Max Disp / Tip Disp Mag, K_G rebuild lines, and with a reference the per-window relative difference over the common windows
(tip Y flap, tip X edge, thrust, torque, power): at the last common window, max |.| and mean over the last 20 windows."""
import csv, os, re, sys
import numpy as np
run = sys.argv[1]; ref = sys.argv[2] if len(sys.argv) > 2 else None
def bem(p):
    with open(os.path.join(p, "bem_fsi_results", "bem_report.csv")) as f:
        r = csv.reader(f); h = next(r); rows = [q for q in r if len(q) == len(h)]
    a = np.array([[float(x) for x in q] for q in rows]).reshape(-1, len(h)); return {c: a[:, i] for i, c in enumerate(h)}, a
def its(p):
    rows = []
    with open(os.path.join(p, "precice-Solid-iterations.log")) as f:
        next(f)
        for ln in f:
            q = ln.split()
            if len(q) >= 4: rows.append((int(q[0]), int(q[2]), int(q[3])))
    return np.array(rows).reshape(-1, 3)
def lines(p, name, pat):
    return [l.strip() for l in open(os.path.join(p, name), errors="replace") if re.search(pat, l, re.I)]
d, a = bem(run); n = len(a); t = d["Time [s]"]
print(f"run {run}\nwindows in bem_report.csv {n}, last t {t[-1]:.2f} s, non-finite cells {int((~np.isfinite(a)).sum())}; "
      f"nan/inf lines solid.log {len(lines(run, 'solid.log', r'\bnan\b|\binf\b'))}, fluid.log {len(lines(run, 'fluid.log', r'\bnan\b|\binf\b'))}")
it = its(run); k = it[:, 1]
print(f"iterations: windows {len(it)}, mean {k.mean():.3f}, max {k.max()} (window {int(it[k.argmax(), 0])}), windows at 30: {[int(w) for w, i, c in it if i >= 30]}, "
      f"Convergence != 1: {[int(w) for w, i, c in it if c != 1]}, windows >= 9 its: {int((k >= 9).sum())}")
ratio = d["Max Disp [m]"] / d["Tip Disp Mag [m]"]; late = t > 1.0
print(f"Max Disp / Tip Disp Mag: max over all windows {ratio.max():.5f}" + (f", after 1 s {ratio[late].max():.5f}" if late.any() else ", (no window after 1 s yet)"))
print(f"tip Y {d['Tip Disp Y [m]'][-1]:.4f} m, tip X {d['Tip Disp X [m]'][-1]:.4f} m, thrust {d['Thrust [N]'][-1]:.4e}, torque {d['Torque [N.m]'][-1]:.4e}, power {d['Power [W]'][-1]:.4e} at window {n}")
for l in lines(run, "solid.log", r"K_G rebuilt at step"): print("K_G:", l[:200])
if ref:
    r, _ = bem(ref); m = min(n, len(r["Time [s]"]))
    print(f"\nvs {ref}: common windows {m}")
    for c in ("Tip Disp Y [m]", "Tip Disp X [m]", "Thrust [N]", "Torque [N.m]", "Power [W]"):
        rel = (d[c][:m] - r[c][:m]) / np.abs(r[c][:m])
        print(f"  {c:16s} last window {rel[-1]:+.3e}  max|.| {np.abs(rel).max():.3e}  mean last 20 {rel[-20:].mean():+.3e}  run {d[c][m-1]:.5e} ref {r[c][m-1]:.5e}")
