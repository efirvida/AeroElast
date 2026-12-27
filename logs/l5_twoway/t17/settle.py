"""T17 settling analysis (step 1 of the T17 N20 task): settle_series.npz (settle_data.py) -> settle.json + settle.md.

    scripts/aeroenv.sh python logs/l5_twoway/t17/settle.py logs/l5_twoway/t17/settle_series.npz logs/l5_twoway/t17/settle [--ref <T15 bem_report.csv>]

Contents: (a) the T15 / T5f settling criteria (tools/l5tw_t5f_core.stable_to: growth last/prev 5 s; l5tw_t5_core.drift_pct: last whole revolution vs previous) evaluated on the T17
series; (b) peak-to-peak and envelope per 4 s block, the cycle-by-cycle growth rate and the frequency vs time (peak spacing and zero-padded FFT per 12 s block); (c) the whole-revolution
means (7 revolutions back from 60 s) and the means over the last 1 / 2 / 4 revolutions per quantity; (d) the same on the T15 run for contrast (bem_report.csv only).
Nothing here changes the T15 averaging definition (last whole revolution, T_rev = 60 / 7.56 s).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

REPO = Path("/scratch/leahk/eduardo.donestevez/fem-shell")
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t5f_core as F  # noqa: E402

T_REV = 60.0 / 7.56
SERIES = {"thrust": 1e-6, "torque": 1e-6, "power": 1e-6, "tip_flap_node": 1.0, "tip_edge_node": 1.0, "twist_prod_0.6": 1.0, "twist_prod_0.8": 1.0, "twist_prod_0.95": 1.0}


def rev_means(t, y, n=7, t_end=60.0):
    out = []
    for b in range(n):
        te = t_end - b * T_REV
        m = C5.rev_mask(t, te, T_REV, 0)
        if m.sum() < int(0.99 * T_REV / 0.01):
            break
        out.append(float(y[m].mean()))
    return out


def window_mean(t, y, k, t_end=60.0):
    """Mean over the last k whole revolutions."""
    m = (t > t_end - k * T_REV + 1e-9) & (t <= t_end + 1e-9)
    return float(y[m].mean())


def cycles(t, y):
    """Maxima / minima of a quasi-periodic series: arrays (t_max, y_max, t_min, y_min)."""
    pk, _ = find_peaks(y, distance=40, prominence=0.15 * np.ptp(y[: int(10 / 0.01)]))
    vl, _ = find_peaks(-y, distance=40, prominence=0.15 * np.ptp(y[: int(10 / 0.01)]))
    return t[pk], y[pk], t[vl], y[vl]


def analyse(d, key_scale):
    t = d["t"]
    res: dict = {}
    for key, sc in key_scale.items():
        y = d[key] * sc
        rm = rev_means(t, y)
        r = {"rev_means_last_first": rm, "mean_last1": window_mean(t, y, 1), "mean_last2": window_mean(t, y, 2), "mean_last4": window_mean(t, y, 4),
             "drift_last_vs_prev_pct": 100.0 * (rm[0] / rm[1] - 1.0) if rm[1] else None, "last_rev_p2p": float(np.ptp(y[C5.rev_mask(t, 60.0, T_REV, 0)])),
             "last_rev_std": float(y[C5.rev_mask(t, 60.0, T_REV, 0)].std())}
        r["p2p_over_abs_mean_pct"] = 100.0 * r["last_rev_p2p"] / abs(r["mean_last1"]) if r["mean_last1"] else None
        blocks = []
        for b0 in range(0, 60, 4):
            m = (t > b0) & (t <= b0 + 4)
            blocks.append({"t0": b0, "min": float(y[m].min()), "mean": float(y[m].mean()), "max": float(y[m].max()), "p2p": float(np.ptp(y[m]))})
        r["blocks_4s"] = blocks
        res[key] = r
    return res


def growth(t, y):
    """Cycle-by-cycle half peak-to-peak (max_n - min_n)/2 of y and a log-linear growth rate over [t0, t1] windows."""
    tm, ym, tv, yv = cycles(t, y)
    n = min(len(tm), len(tv))
    amp = 0.5 * (ym[:n] - yv[:n])
    tc = 0.5 * (tm[:n] + tv[:n])
    out = {"t_cycle": tc.tolist(), "amp": amp.tolist(), "period_s": np.diff(tm).tolist()}
    rates = {}
    for a, b in [(6, 20), (12, 30), (20, 40), (30, 50), (44, 60)]:
        m = (tc >= a) & (tc <= b)
        if m.sum() >= 3:
            p = np.polyfit(tc[m], np.log(np.abs(amp[m])), 1)
            rates[f"{a}-{b}"] = {"sigma_per_s": float(p[0]), "efold_s": float(1.0 / p[0]) if p[0] else None, "amp_start": float(np.exp(np.polyval(p, a))), "amp_end": float(np.exp(np.polyval(p, b)))}
    out["rates"] = rates
    return out


def spectrum(t, y, a, b):
    m = (t > a) & (t <= b)
    yy = y[m] - y[m].mean()
    w = np.hanning(len(yy))
    n = 2**17
    Fq = np.abs(np.fft.rfft(yy * w, n))
    f = np.fft.rfftfreq(n, 0.01)
    sel = (f > 0.3) & (f < 1.2)
    i = int(np.argmax(np.where(sel, Fq, 0.0)))
    pk, _ = find_peaks(Fq, height=Fq.max() * 0.05, distance=int(0.1 / (f[1] - f[0])))
    return {"window": [a, b], "f_dominant_hz": float(f[i]), "peaks": [(round(float(f[j]), 3), round(float(Fq[j] / Fq[i]), 3)) for j in pk if f[j] < 4.0][:8]}


def main(npz: Path, out: Path, ref: Path | None):
    d = np.load(npz)
    t = d["t"]
    doc: dict = {"T_REV_s": T_REV, "definition": "T15/T5f: mean over the last whole revolution (t_end - T_rev, t_end], T_rev = 60/7.56 s, 794 windows of 0.01 s; settled indicator = last vs previous revolution"}
    doc["quantities"] = analyse(d, SERIES)
    st = F.stable_to(t, d["max_disp"], 60.0)
    doc["T15_criterion_stable_to"] = st
    doc["T15_criterion_max_disp_last_5s"] = float(d["max_disp"][t > 55].max())
    gk = {}
    for key in ("tip_flap_node", "tip_edge_node", "torque", "twist_prod_0.95"):
        gk[key] = growth(t, d[key])
    doc["growth"] = {k: {"rates": v["rates"], "period_s_first5_last5": [v["period_s"][:5], v["period_s"][-5:]]} for k, v in gk.items()}
    doc["growth_cycles_tip_flap_node"] = {"t_cycle": gk["tip_flap_node"]["t_cycle"], "amp": gk["tip_flap_node"]["amp"]}
    doc["spectrum_tip_flap_node"] = [spectrum(t, d["tip_flap_node"], a, b) for a, b in [(2, 14), (14, 26), (26, 38), (38, 50), (48, 60)]]
    doc["spectrum_last_rev"] = {k: spectrum(t, d[k], 60 - T_REV, 60) for k in ("tip_flap_node", "tip_edge_node", "torque", "twist_prod_0.95")}
    # snapshot (2 s) nodal series
    ts = d["t_snap"]
    sn = {}
    for k in d.files:
        if k.startswith("snap_"):
            sn[k[5:]] = d[k].tolist()
    doc["snapshots"] = {"t": ts.tolist(), **sn}
    if ref is not None:
        r = C5.read_csv_columns(ref)
        tr = r["Time [s]"]
        c = {}
        for key, col, sc in (("thrust", "Thrust [N]", 1e-6), ("torque", "Torque [N.m]", 1e-6), ("power", "Power [W]", 1e-6), ("tip_flap_node", "Tip Disp Y [m]", 1.0), ("tip_edge_node", "Tip Disp X [m]", 1.0)):
            y = r[col] * sc
            m = C5.rev_mask(tr, 60.0, T_REV, 0)
            rm = rev_means(tr, y)
            c[key] = {"rev_means_last_first": rm, "last_rev_p2p": float(np.ptp(y[m])), "last_rev_mean": float(y[m].mean())}
        doc["T15_contrast"] = c
        doc["T15_stable_to"] = F.stable_to(tr, r["Max Disp [m]"], 60.0)
    out.with_suffix(".json").write_text(json.dumps(doc, indent=1, default=float))
    # markdown
    L = ["# T17 N20 settling analysis (generated by settle.py; numbers in settle.json)", "",
         f"T15 definition kept: mean over the last whole revolution, T_rev = {T_REV:.4f} s (794 windows). T15 criteria on this run: `stable_to` = {st}.", "",
         "## Revolution means (last first, 7 revolutions back from 60 s) and window choice", "",
         "| quantity | rev means (last ... first) | last 1 | last 2 | last 4 | last vs prev rev % | last-rev p2p | p2p / |mean| % |", "|---|---|---|---|---|---|---|---|"]
    for k, r in doc["quantities"].items():
        L.append(f"| {k} | {' / '.join(f'{v:.4g}' for v in r['rev_means_last_first'])} | {r['mean_last1']:.5g} | {r['mean_last2']:.5g} | {r['mean_last4']:.5g} | {r['drift_last_vs_prev_pct']:+.2f} | {r['last_rev_p2p']:.4g} | {r['p2p_over_abs_mean_pct']:.0f} |")
    L += ["", "## Tip flap (tip node) per 4 s block", "", "| t s | min m | mean m | max m | p2p m |", "|---|---|---|---|---|"]
    for b in doc["quantities"]["tip_flap_node"]["blocks_4s"]:
        L.append(f"| {b['t0']}-{b['t0'] + 4} | {b['min']:.2f} | {b['mean']:.2f} | {b['max']:.2f} | {b['p2p']:.2f} |")
    L += ["", "## Cycle-by-cycle growth of the half peak-to-peak (log-linear fit per window; sigma > 0 = growing)", "", "| quantity | window s | sigma 1/s | e-fold s | amp start | amp end |", "|---|---|---|---|---|---|"]
    for k, v in doc["growth"].items():
        for w, r in v["rates"].items():
            L.append(f"| {k} | {w} | {r['sigma_per_s']:+.4f} | {r['efold_s']:.1f} | {r['amp_start']:.3g} | {r['amp_end']:.3g} |")
    L += ["", "## Frequency of the tip flap (zero-padded FFT, Hann)", "", "| window s | dominant Hz | peaks (Hz, relative height) |", "|---|---|---|"]
    for s in doc["spectrum_tip_flap_node"]:
        L.append(f"| {s['window'][0]}-{s['window'][1]} | {s['f_dominant_hz']:.3f} | {s['peaks']} |")
    if ref is not None:
        L += ["", "## Contrast: T15 N20 (quasi-static stepper), same definitions", "", f"`stable_to` {doc['T15_stable_to']}", "", "| quantity | last-rev mean | last-rev p2p | rev means (last ... first) |", "|---|---|---|---|"]
        for k, v in doc["T15_contrast"].items():
            L.append(f"| {k} | {v['last_rev_mean']:.5g} | {v['last_rev_p2p']:.3g} | {' / '.join(f'{x:.4g}' for x in v['rev_means_last_first'])} |")
    out.with_suffix(".md").write_text("\n".join(L) + "\n")
    print(f"written {out}.json / .md")


if __name__ == "__main__":
    ref = None
    args = sys.argv[1:]
    if "--ref" in args:
        i = args.index("--ref")
        ref = Path(args[i + 1])
        args = args[:i] + args[i + 2 :]
    main(Path(args[0]), Path(args[1]), ref)
