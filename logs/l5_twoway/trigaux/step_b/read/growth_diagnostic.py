"""T118 read, DIAGNOSTIC ONLY: why the G-H growth measure fails. Prints ratios only (no TG level). Changes no gate."""
import os, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[5] / "tools"))
import l5tw_t5_core as C5
S = Path(os.environ["SCRATCH"]) / "l5_twoway"
for name, run, T in (("N20", S / "t118/n20-11797715", 60 / 6.45), ("N30", S / "t118/n30-11797716", 60 / 6.45), ("REF rated, no gravity", S / "t64/n20_sv_tight60_t64_kgu_false-11790528", 60 / 7.56)):
    b = C5.read_csv_columns(run / "bem_fsi_results/bem_report.csv")
    t = np.asarray(b["Time [s]"], float); u = np.asarray(b["Max Disp [m]"], float)
    mx = lambda a, c: u[(t > a + 1e-9) & (t <= c + 1e-9)].max()
    print(f"== {name}: T_rev {T:.4f} s; 5 s = {5 / T:.3f} rev")
    print("  tool-form 5 s / 5 s growth, end time swept 50..60 s:", " ".join(f"{e}:{mx(e - 5, e) / mx(e - 10, e - 5):.5f}" for e in range(50, 61)))
    print("  whole-revolution max ratio, last/prev, prev/prev2, prev2/prev3:", " ".join(f"{mx(60 - (k + 1) * T, 60 - k * T) / mx(60 - (k + 2) * T, 60 - (k + 1) * T):.7f}" for k in range(3)))
    p = lambda k: (lambda v: v.max() - v.min())(u[(t > 60 - (k + 1) * T + 1e-9) & (t <= 60 - k * T + 1e-9)])
    print("  peak-to-peak of max|U| / mean, last rev:", f"{p(0) / u[t > 60 - T].mean():.5f}", " pk-pk last/prev, prev/prev2:", f"{p(0) / p(1):.6f} {p(1) / p(2):.6f}")
    if "REF" not in name:
        q = C5.read_csv_columns(run / "results/rotor_performance.csv"); tq = np.asarray(q["Time [s]"], float); g = np.asarray(q["Gravity Torque [Nm]"], float)
        m = tq > 60 - 4 * T; w = tq[m] * 2 * np.pi / T
        A = np.c_[np.ones(m.sum()), np.cos(w), np.sin(w), np.cos(2 * w), np.sin(2 * w)]; c = np.linalg.lstsq(A, g[m], rcond=None)[0]
        a1, a2 = np.hypot(c[1], c[2]), np.hypot(c[3], c[4])
        print(f"  G-P5 harmonic (4 rev fit of Gravity Torque): 2P/1P {a2 / a1:.2e}, mean/1P {c[0] / a1:.2e}, residual rms/1P {np.std(g[m] - A @ c) / a1:.2e}")
