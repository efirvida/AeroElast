"""L5 T62 (odd/tasks/l5-two-way.md S5 S11): assembles the T62 products (census, replay, start-up replay) and the tip-velocity statistics of ``bem_report.csv`` into ``summary.json`` / ``summary.md``.

    scripts/aeroenv.sh python tools/l5tw_t62_report.py --out logs/l5_twoway/t62

Reads only files already written by ``tools/l5tw_t62_census.py``, ``tools/l5tw_t62_replay.py`` and ``tools/l5tw_t62_startup.py``; the readings applied are the pre-set ones of ``logs/l5_twoway/t62/README.md``.
Pure helpers are tested in ``tools/tests/test_l5tw_t62_report.py``.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t62_census as CEN  # noqa: E402

RUNS = {
    "t59": "/scratch/leahk/eduardo.donestevez/l5_twoway/t59/n20_sv_tight60_follow_kgu_false-11789095",
    "t51": "/scratch/leahk/eduardo.donestevez/l5_twoway/t51/n20_sv_tight60_kgu_false-11786724",
}


def tip_velocity_stats(t, y, vx_tip: float) -> dict:
    """Per time class (``CEN.time_class`` plus ``first_0.7s`` and ``0.7_to_20s``): the largest ``|dY_tip/dt|`` (central difference over the stored windows), its ratio to ``vx_tip`` (the axial wind of the tip
    strip, m/s) and the number of windows with ``|v| >= vx_tip``."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    v = np.abs(np.gradient(y, t))
    classes = {c: np.array([CEN.time_class(float(x)) == c for x in t]) for c in ("startup", "settled", "read")}
    classes["first_0.7s"] = t <= 0.7 + 1e-9
    classes["0.7_to_20s"] = (t > 0.7 + 1e-9) & (t < CEN.START_END - 1e-9)
    out = {}
    for c, m in classes.items():
        mx = float(v[m].max()) if m.any() else None
        hot = m & (v >= 0.9 * vx_tip)
        out[c] = {"n_windows": int(m.sum()), "max_abs_v": mx, "max_abs_v_over_vx": None if mx is None else mx / vx_tip, "n_windows_ge_vx": int((v[m] >= vx_tip).sum()),
                  "n_windows_ge_0p9_vx": int(hot.sum()), "last_t_ge_0p9_vx": float(t[hot].max()) if hot.any() else None}
    return out


def predicted_per_strip(windows: dict, iterations: dict) -> dict:
    """Predicted ``NaNs at`` lines per strip from the start-up replay: for each window (key = time in s) the pooled per-strip events of its 17 calls times the window's iterations (``KeyError`` if missing)."""
    out: dict = {}
    for t, w in windows.items():
        n_it = None
        for k, n in w["summary"]["events_per_strip"].items():
            n_it = iterations[int(round(float(t) / 0.01))] if n_it is None else n_it
            out[int(k)] = out.get(int(k), 0) + n * n_it
    return dict(sorted(out.items()))


def neighbour_fill(values, flags):
    """E1 of README M3: per strip (column), each flagged window takes the mean of the nearest UNflagged window before and after it (the one that exists at an end); NaN when the strip has no unflagged window.
    ``values`` is not modified."""
    values, flags = np.array(values, float), np.asarray(flags, bool)
    out = values.copy()
    for k in range(values.shape[1]):
        good = np.flatnonzero(~flags[:, k])
        for w in np.flatnonzero(flags[:, k]):
            before, after = good[good < w], good[good > w]
            side = ([values[before[-1], k]] if before.size else []) + ([values[after[0], k]] if after.size else [])
            out[w, k] = float(np.mean(side)) if side else np.nan
    return out


def load_share(Np, Tp, r, dr, flagged, est_np, est_tp) -> dict:
    """First-order share of the restored strips in the rotor loads of one window: thrust ``~ sum Np dr``, torque ``~ sum Tp r dr`` (the zeroed strips counted with ``est_np`` / ``est_tp`` in the total)."""
    Np, Tp, r, dr, f = (np.asarray(x, float) for x in (Np, Tp, r, dr, flagged))
    f = f.astype(bool)
    thrust0, torque0 = float(np.sum(Np * dr)), float(np.sum(Tp * r * dr))
    dt, dq = float(np.sum(np.asarray(est_np)[f] * dr[f])), float(np.sum(np.asarray(est_tp)[f] * r[f] * dr[f]))
    return {"thrust": dt / (thrust0 + dt), "torque": dq / (torque0 + dq)}


def m1_verdict(real_azimuth_hits_read: int, replay_events_read: int, replay_states_read: int) -> dict:
    """The pre-set reading of README M1 applied to the converged iteration inside the read window: no hit in the real-azimuth call of any read window and no failure in any of the 17 calls of the replayed read
    states => not contaminated; any => contaminated (go to M3); no replayed state => no claim (``None``)."""
    if replay_states_read == 0:
        return {"contaminated": None, "note": "no replayed state in the read window: only the real-azimuth census is available, the 16 sector calls are NOT shown"}
    bad = real_azimuth_hits_read > 0 or replay_events_read > 0
    return {"contaminated": bool(bad), "note": f"real-azimuth hits in the read window {real_azimuth_hits_read}, failures in the 17 calls of {replay_states_read} replayed read-window states {replay_events_read}"}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path, required=True, help="directory holding census_*.json, replay_*.json, startup_t59.json; summary.json is written there")
    ap.add_argument("--vx-tip", type=float, default=10.508, help="axial wind of the tip strip at the real azimuth (m/s), from replay_t59.json (strip 52)")
    a = ap.parse_args(argv)
    out: dict = {"runs": {}}
    st = a.out / "startup_t59.json"
    for lab, run in RUNS.items():
        cen = json.loads((a.out / f"census_{lab}.json").read_text())
        rows = list(csv.reader(open(Path(run) / "bem_fsi_results" / "bem_report.csv")))
        d = np.array(rows[1:], float)
        vel = tip_velocity_stats(d[:, 0], d[:, rows[0].index("Tip Disp Y [m]")], a.vx_tip)
        rep = json.loads((a.out / f"replay_{lab}.json").read_text())
        read_states = [s for t, s in rep["states"].items() if 54.0 - 1e-9 <= float(t) <= 60.0 + 1e-9]
        v = m1_verdict(cen["windows"]["windows_with_any"]["read"], sum(s["summary"]["n_events"] for s in read_states), len(read_states))
        out["runs"][lab] = {
            "nan_lines": cen["log"]["nan"]["n_lines"], "per_strip_lines": cen["log"]["nan"]["per_strip"], "triples": cen["log"]["nan"]["triples"], "block": cen["log"]["block"],
            "evaluation_fraction": cen["evaluation_fraction"], "windows": cen["windows"], "fluid_iterations": cen["fluid_iterations"],
            "replay": {t: {"n_events": s["summary"]["n_events"], "n_nan": s["summary"]["n_events_nan"], "G1": s.get("gate_G1_Np_vs_stored"), "G2": s.get("gate_G2_real_azimuth_flags", {}).get("equal")} for t, s in rep["states"].items()},
            "replay_rigid": rep["rigid"]["summary"], "tip_velocity": vel, "m1_verdict_read_window": v,
        }
        npz = np.load(a.out / f"census_{lab}.npz")
        z = np.asarray(npz["zeroed"], bool)
        e_np, e_tp = neighbour_fill(npz["Np"], z), neighbour_fill(npz["Tp"], z)
        shares = []
        for w in np.flatnonzero(z.any(1)):
            sh = load_share(npz["Np"][w], npz["Tp"][w], npz["r"], npz["dr"][w], z[w], e_np[w], e_tp[w])
            shares.append({"t": float(npz["t"][w]), "strips": np.flatnonzero(z[w]).tolist(), **sh})
        out["runs"][lab]["e1_share_real_azimuth"] = {"n_windows": len(shares), "max_thrust": max(x["thrust"] for x in shares), "max_torque": max(x["torque"] for x in shares),
                                                     "mean_thrust": float(np.mean([x["thrust"] for x in shares])), "mean_torque": float(np.mean([x["torque"] for x in shares])), "windows": shares}
        if lab == "t59" and st.exists():
            su = json.loads(st.read_text())
            iters = {w: n for (w, _t, n, _c) in CEN.parse_iterations((Path(run) / "precice-Fluid-iterations.log").read_text())}
            out["runs"][lab]["startup_predicted_per_strip"] = predicted_per_strip(su["windows"], iters)
            out["runs"][lab]["startup_predicted_lines"] = su["predicted_lines"]["lines"]
            out["runs"][lab]["startup_G3"] = su["G3"]
    (a.out / "summary.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
    for lab, r in out["runs"].items():
        print(lab, "lines", r["nan_lines"], "windows with a hit", r["windows"]["windows_with_any"], "verdict", r["m1_verdict_read_window"])
        e = r["e1_share_real_azimuth"]
        print(lab, f"E1 share of the zeroed strips, real-azimuth call, {e['n_windows']} start-up windows: thrust max {100 * e['max_thrust']:.3f} % mean {100 * e['mean_thrust']:.3f} %, torque max {100 * e['max_torque']:.3f} % mean {100 * e['mean_torque']:.3f} %")
        print(lab, "tip velocity (max |v|, n >= Vx, n >= 0.9 Vx, last t >= 0.9 Vx)", {c: (round(x["max_abs_v"], 3), x["n_windows_ge_vx"], x["n_windows_ge_0p9_vx"], x["last_t_ge_0p9_vx"]) for c, x in r["tip_velocity"].items()})
    return 0


if __name__ == "__main__":
    sys.exit(main())
