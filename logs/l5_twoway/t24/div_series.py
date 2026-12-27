"""L5 T24 divergence diagnostic, hypotheses 5/6: time series of the A-B, B-C, B-D differences (read only).

usage: div_series.py
For tip Y and thrust: block means (50 windows) of the run values and of the relative differences, the
oscillation envelope (peak-to-peak per 100 windows), the decay rate of the envelope in A, B, C, D, and the
difference spectrum (dominant frequency of A-B over windows 51-662).
"""
import csv
import os

import numpy as np

R = os.path.join(os.environ["SCRATCH"], "l5_twoway")
RUNS = {"A": "t20/n20_sv_on-11778983", "B": "t24/n20_sv_kgu0-11779467",
        "C": "t24/n20_sv_kgu0_repeat-11779716", "D": "t24/n20_sv_kgu1_t22snap-11779762"}


def bem(k):
    with open(os.path.join(R, RUNS[k], "bem_fsi_results", "bem_report.csv")) as f:
        rd = csv.reader(f)
        h = next(rd)
        a = np.array([[float(x) for x in r] for r in rd])
    return {c: a[:, i] for i, c in enumerate(h)}


def main():
    B = {k: bem(k) for k in RUNS}
    for col in ["Tip Disp Y [m]", "Thrust [N]"]:
        print(f"\n===== {col}: block means over 50 windows (window range, value in A, B, C, D)")
        for i in range(0, 700, 50):
            sl = slice(i, i + 50)
            print(f"  w{i+1:4d}-{i+50:4d}  " + "  ".join(f"{k}={B[k][col][sl].mean():.6g}" for k in RUNS))
        print(f"  relative differences (first-second) per 50-window block: A-B | B-C | B-D")
        for i in range(0, 700, 50):
            sl = slice(i, i + 50)
            out = []
            for a, b in (("A", "B"), ("B", "C"), ("B", "D")):
                x, y = B[a][col][sl], B[b][col][sl]
                out.append(f"{((x - y) / np.abs(y)).mean():+.2e}")
            print(f"  w{i+1:4d}-{i+50:4d}  " + "  ".join(out))
    col = "Tip Disp Y [m]"
    print("\n===== oscillation envelope: peak-to-peak of tip Y per 100 windows (1 s)")
    for i in range(0, 700, 100):
        sl = slice(i, i + 100)
        print(f"  w{i+1:4d}-{i+100:4d}  " + "  ".join(f"{k}={np.ptp(B[k][col][sl]):.4e}" for k in RUNS))
    print("\n===== spectrum of the tip-Y difference over windows 51-662 (dt = 0.01 s)")
    for a, b in (("A", "B"), ("B", "C"), ("B", "D")):
        d = (B[a][col][:700] - B[b][col][:700])[50:662]
        t = np.arange(len(d)) * 0.01
        d0 = d - np.polyval(np.polyfit(t, d, 1), t)
        sp = np.abs(np.fft.rfft(d0 * np.hanning(len(d0))))
        fr = np.fft.rfftfreq(len(d0), 0.01)
        top = np.argsort(sp)[::-1][:3]
        print(f"  {a}-{b}: mean {d.mean():+.4e} m, std after linear detrend {d0.std():.3e} m, dominant freq (Hz): "
              + ", ".join(f"{fr[j]:.3f}" for j in top)
              + f" ; rms of difference {np.sqrt((d**2).mean()):.3e}")
    # envelope decay of tip Y oscillation: log of per-100 window pk-pk
    print("\n===== exponential decay rate of the envelope (log pk-pk per 100 windows, windows 101-662)")
    for k in RUNS:
        n = min(len(B[k][col]), 700)
        x = []
        for i in range(100, min(n, 700) - 99, 100):
            x.append(np.ptp(B[k][col][i:i + 100]))
        if len(x) >= 3:
            tt = np.arange(len(x)) * 1.0
            p = np.polyfit(tt, np.log(x), 1)
            print(f"  {k}: pk-pk per second {['%.3e' % v for v in x]} -> rate {p[0]:+.3f} /s")


if __name__ == "__main__":
    main()
