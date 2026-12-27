"""T18 analysis (odd/tasks/l5-two-way.md T18): growth / decay rate, frequency and mean of the tip-flap oscillation of each run.

    scripts/aeroenv.sh python -I logs/l5_twoway/t18/analyze.py [--t0 6] [--t1 inf] [--amin 0.02] [--col "Tip Disp Y [m]"] [--md out.md] [--json out.json] \
        tag=<run dir> [tag=<run dir> ...]

Input: <run dir>/bem_fsi_results/bem_report.csv (one row per window, dt 0.01 s); the series is the tip-node flap (column "Tip Disp Y [m]", the
quantity T17 reported; works on a run that is still going).  No other file is read; nothing is written unless --md / --json is given.

Method (all of it deterministic):
  1. series y(t) for t0 <= t <= t1 (t0 default 6 s: the start-up transient of the blade released from rest is the first ~6 s, T17 README section 6);
  2. dominant frequency f0 = FFT peak of y - mean in 0.2-3 Hz (hann window, zero padded x8, parabolic refinement);
  3. envelope: the interval is cut into non-overlapping blocks of 1.1 / f0 seconds (one period and a bit); A_j = (max - min) / 2 of the block, at the block
     mid time.  This is insensitive to the 2f content of the saturated oscillation and to a drifting mean (single-extremum detection was tried first
     and gave alternating amplitudes on the T17 data); blocks are used while A_j >= amin (a decaying run stops at the first block below amin);
  4. growth rate sigma [1/s] = slope of ln A_j vs t, ordinary least squares, with the OLS standard error (successive blocks are not independent, so the
     error is a lower bound; the same fit on the first and the second half of the blocks is printed as a consistency check, because a saturating
     oscillation has no single rate); sigma > 0 growth, < 0 decay; "net" = verdict at 2 standard errors;
  5. frequency f [Hz] = FFT peak over the whole blocks used, and over their first / second half (the T17 frequency drifts 0.79 -> 0.74 Hz);
  6. mean [m] = average of y over the whole blocks used; half-amplitude first -> last block and maximum.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

COL_T = "Time [s]"


def read_series(run: Path, col: str) -> tuple[np.ndarray, np.ndarray]:
    path = run / "bem_fsi_results" / "bem_report.csv"
    t, y = [], []
    with open(path) as fh:
        for row in csv.DictReader(fh):
            try:
                t.append(float(row[COL_T]))
                y.append(float(row[col]))
            except (ValueError, KeyError, TypeError):
                break  # a partially written last line of a live run
    return np.asarray(t), np.asarray(y)


def fft_peak(t: np.ndarray, y: np.ndarray, fmin: float = 0.2, fmax: float = 3.0) -> float:
    """dominant frequency [Hz]: hann-windowed FFT, zero padded x8, parabolic refinement of the peak bin."""
    dt = float(np.median(np.diff(t)))
    z = (y - y.mean()) * np.hanning(len(y))
    n = 8 * len(z)
    spec = np.abs(np.fft.rfft(z, n))
    f = np.fft.rfftfreq(n, dt)
    m = np.flatnonzero((f >= fmin) & (f <= fmax))
    i = int(m[np.argmax(spec[m])])
    if 0 < i < len(spec) - 1:
        a_, b_, c_ = spec[i - 1], spec[i], spec[i + 1]
        den = a_ - 2 * b_ + c_
        if den != 0:
            return float(f[i] + 0.5 * (a_ - c_) / den * (f[1] - f[0]))
    return float(f[i])


def ols(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """slope and its OLS standard error."""
    if len(x) < 3:
        return float("nan"), float("nan")
    A = np.vstack([x, np.ones_like(x)]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    r = y - A @ coef
    s2 = float(r @ r) / (len(x) - 2)
    sxx = float(((x - x.mean()) ** 2).sum())
    return float(coef[0]), math.sqrt(s2 / sxx) if sxx > 0 else float("nan")


def analyse(t: np.ndarray, y: np.ndarray, t0: float, t1: float, amin: float) -> dict:
    sel = (t >= t0) & (t <= t1)
    out: dict = {"n_windows": int(len(t)), "t_end": float(t[-1]) if len(t) else float("nan")}
    if sel.sum() < 200:
        out["error"] = f"only {int(sel.sum())} windows in [{t0}, {t1}]"
        return out
    ts, ys = t[sel], y[sel]
    dt = float(np.median(np.diff(ts)))
    f0 = fft_peak(ts, ys)
    tw = 1.1 / f0  # one non-overlapping block per (slightly more than one) period: robust to the 2f content and to a drifting mean
    nb = max(1, int(round(tw / dt)))
    amps, tmid, means = [], [], []
    for j in range(len(ys) // nb):
        blk = ys[j * nb : (j + 1) * nb]
        amps.append(0.5 * float(blk.max() - blk.min()))
        tmid.append(float(ts[j * nb : (j + 1) * nb].mean()))
        means.append(float(blk.mean()))
    amps, tmid, means = np.asarray(amps), np.asarray(tmid), np.asarray(means)
    keep = amps >= amin
    # a decaying run: stop at the first block that falls below amin (later blocks are noise / the static offset)
    if not keep.all():
        first_bad = int(np.argmin(keep))
        keep[first_bad:] = False
    out.update({"t0": float(ts[0]), "t1": float(ts[-1]), "f_fft_Hz": f0, "n_blocks": int(len(amps))})
    if keep.sum() < 5:
        out["error"] = f"only {int(keep.sum())} period blocks with half-amplitude >= {amin} m"
        return out
    tm, am = tmid[keep], amps[keep]
    sig, se = ols(tm, np.log(am))
    h = len(tm) // 2
    s1, e1 = ols(tm[:h], np.log(am[:h]))
    s2, e2 = ols(tm[h:], np.log(am[h:]))
    i0, i1 = int(np.flatnonzero(keep)[0]) * nb, (int(np.flatnonzero(keep)[-1]) + 1) * nb  # whole blocks
    seg_t, seg = ts[i0:i1], ys[i0:i1]
    f_a = fft_peak(seg_t[: len(seg) // 2], seg[: len(seg) // 2]) if len(seg) >= 400 else float("nan")
    f_b = fft_peak(seg_t[len(seg) // 2 :], seg[len(seg) // 2 :]) if len(seg) >= 400 else float("nan")
    verdict = "growth" if sig - 2 * se > 0 else ("decay" if sig + 2 * se < 0 else "neutral (|sigma| < 2 se)")
    out.update(
        {
            "fit_t_from": float(tm[0] - tw / 2), "fit_t_to": float(tm[-1] + tw / 2), "n_cycles": float(len(tm) * tw * f0),
            "sigma_per_s": sig, "sigma_se": se, "sigma_first_half": s1, "sigma_first_half_se": e1, "sigma_second_half": s2, "sigma_second_half_se": e2,
            "f_Hz": fft_peak(seg_t, seg), "f_first_half_Hz": f_a, "f_second_half_Hz": f_b,
            "mean_m": float(seg.mean()), "mean_first_block_m": float(means[keep][0]), "mean_last_block_m": float(means[keep][-1]),
            "amp_first_m": float(am[0]), "amp_last_m": float(am[-1]), "amp_max_m": float(am.max()),
            "verdict": verdict, "e_fold_s": (1.0 / abs(sig)) if sig else float("inf"),
        }
    )
    return out


def row(tag: str, r: dict) -> str:
    if "sigma_per_s" not in r:
        return f"| {tag} | {r['n_windows']} | {r.get('t_end', float('nan')):.2f} | - | - | - | - | - | - | - | - | {r.get('error', '?')} |"
    return (
        f"| {tag} | {r['n_windows']} | {r['t_end']:.2f} | {r['fit_t_from']:.1f}-{r['fit_t_to']:.1f} ({r['n_cycles']:.1f} cyc) "
        f"| {r['sigma_per_s']:+.4f} +- {r['sigma_se']:.4f} | {r['sigma_first_half']:+.4f} / {r['sigma_second_half']:+.4f} "
        f"| {r['f_Hz']:.3f} ({r['f_first_half_Hz']:.3f} / {r['f_second_half_Hz']:.3f}) | {r['mean_m']:.2f} | {r['amp_first_m']:.2f} -> {r['amp_last_m']:.2f} (max {r['amp_max_m']:.2f}) | {r['verdict']} |"
    )


HEAD = (
    "| run | windows | t_end s | fit interval | sigma 1/s (+- 1 se) | sigma 1st / 2nd half | f Hz (1st / 2nd half) | mean m | half-amplitude m (first -> last) | net |\n"
    "|---|---|---|---|---|---|---|---|---|---|"
)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("runs", nargs="+", help="tag=<run dir>")
    ap.add_argument("--t0", type=float, default=6.0)
    ap.add_argument("--t1", type=float, default=float("inf"))
    ap.add_argument("--amin", type=float, default=0.02, help="smallest half-amplitude [m] admitted to the fit")
    ap.add_argument("--col", default="Tip Disp Y [m]")
    ap.add_argument("--md", type=Path, default=None)
    ap.add_argument("--json", type=Path, default=None)
    a = ap.parse_args()
    lines, doc = [HEAD], {}
    for spec in a.runs:
        tag, _, path = spec.partition("=")
        t, y = read_series(Path(path), a.col)
        r = analyse(t, y, a.t0, a.t1, a.amin)
        r["column"] = a.col
        r["run_dir"] = path
        doc[tag] = r
        lines.append(row(tag, r))
    text = "\n".join(lines)
    print(f"series: '{a.col}' of bem_report.csv; t0={a.t0} s, t1={a.t1} s, amin={a.amin} m")
    print(text)
    if a.md:
        a.md.write_text(text + "\n")
    if a.json:
        a.json.write_text(json.dumps(doc, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
