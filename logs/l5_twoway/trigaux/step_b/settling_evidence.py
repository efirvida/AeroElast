"""Settling evidence from a STORED RATED run (11790528: 10.59 m/s, 7.56 rpm, N20, 60 s): rev-to-rev drift of the tip flap. NOT a number at the Trigaux point."""
import sys
import numpy as np
p = "/scratch/leahk/eduardo.donestevez/l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528/precice-Solid-watchpoint-tip.log"
a = np.loadtxt(p, skiprows=1)
t, y = a[:, 0], a[:, 8]  # Displacement1 = flap (the rotation axis direction), invariant under the rotation about the axis
T = 60 / 7.56
print("tip flap (Displacement1) per whole revolution, T_rev = %.4f s" % T)
means = []
for k in range(int(t[-1] // T)):
    m = (t > k * T - 1e-9) & (t <= (k + 1) * T + 1e-9)
    means.append(y[m].mean())
    print("rev %d  [%.2f, %.2f] s  mean %.6f m  peak-to-peak %.4f m" % (k + 1, k * T, (k + 1) * T, means[-1], np.ptp(y[m])))
means = np.array(means)
print("rev-to-rev drift |m_k - m_(k-1)| (m):", " ".join("%.2e" % d for d in np.abs(np.diff(means))))
print("drift in units of the final mean:", " ".join("%.1e" % (d / abs(means[-1])) for d in np.abs(np.diff(means))))
