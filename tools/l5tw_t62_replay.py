"""L5 T62 (odd/tasks/l5-two-way.md S5 S11): replay of the production BEM evaluation on STORED states of a coupled run, capturing every ``NaNs at k/n`` event of the 17 CCBlade calls of one ``_compute`` (1 real-azimuth
call + 8 + 8 sector calls of ``evaluate``), its cause (README M2) and the effect of restoring the zeroed strips (README M3).

    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python tools/l5tw_t62_replay.py --run $SCRATCH/l5_twoway/t59/n20_sv_tight60_follow_kgu_false-11789095 \\
        --census logs/l5_twoway/t62/census_t59.npz --times 4 10 20 30 40 54 56 58 60 --out logs/l5_twoway/t62/replay_t59.json

Method, gates and the pre-set readings: ``logs/l5_twoway/t62/README.md`` sections 0-1 (written BEFORE this tool ran).  The participant is built from the run's own ``case/fluid.yaml``; each stored snapshot
(``results/<t>/fields.vtu``: ``U``, ``VEL``) is fed to ``_compute_forces`` at the window's azimuth (``rotor_performance.csv``), as ``tools/l5tw_t58_axial.py`` does, plus the stored nodal velocity because the run has
``bem.structural_velocity``.  Measurement only: ``src/`` is untouched; CCBlade's ``distributedAeroLoads`` is wrapped in-process for the duration of the replay.  The helpers at the top are pure
(``tools/tests/test_l5tw_t62_replay.py``).
"""

from __future__ import annotations

import argparse
import contextlib
import io
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t62_census as CEN  # noqa: E402

N_CALLS = 17  # 1 real-azimuth call + 8 + 8 sector calls (tilt != 0 -> nSector = 8; evaluate() is called for the loads and for the coefficients)
EPS = 1e-6  # CCBlade's own epsilon of the phi brackets
# scan of the inflow angle: log-spaced near 0 (a small relative axial speed puts the root at phi ~ Vx_eff / Vy ~ 1e-3 .. 1e-2, between two cells of a uniform grid), then uniform up to pi - eps; and the
# propeller-brake side (-pi/4, -eps)
PHI_POS = np.concatenate([np.geomspace(EPS, 0.1, 400), np.linspace(0.1, np.pi - EPS, 600)[1:]])
PHI_NEG = np.linspace(-np.pi / 4, -EPS, 100)
PHI_SCAN = np.concatenate([PHI_POS, PHI_NEG])


# ------------------------------------------------------------------------------------------------------------
# pure helpers
# ------------------------------------------------------------------------------------------------------------
def find_sign_change(phis, vals):
    """First pair ``(phi_a, phi_b)`` of consecutive FINITE samples of ``vals`` (non-finite samples are skipped) whose signs differ; ``None`` if there is none."""
    phis, vals = np.asarray(phis, float), np.asarray(vals, float)
    ok = np.isfinite(vals)
    p, v = phis[ok], vals[ok]
    for k in range(len(v) - 1):
        if v[k] * v[k + 1] < 0.0:
            return float(p[k]), float(p[k + 1])
    return None


def classify_event(gap: float, ends: dict, scan_root: bool) -> str:
    """README M2 predicates, tested in this order: C1 tip gap ``Rtip - r <= 0``; C3 a non-finite residual at an end of the bracket CCBlade tried; C2 finite ends with the same sign and no sign change anywhere in the
    scan of ``phi``; C2b same signs at the ends but a sign change exists inside the scan (the bracket misses the root); otherwise C4 (opposite signs at finite ends, ``brentq`` should have worked)."""
    if gap <= 0.0:
        return "C1_tip_gap"
    lo, hi = float(ends["lo"]), float(ends["hi"])
    if not (np.isfinite(lo) and np.isfinite(hi)):
        return "C3_nonfinite_end"
    if lo * hi > 0.0:
        return "C2b_bracket_misses_root" if scan_root else "C2_no_sign_change"
    return "C4_other"


def repair_strips(Np, Tp, flagged, estimates: dict):
    """Copies of ``Np, Tp`` with the flagged strips replaced by ``estimates[i] = (Np_i, Tp_i)``; a flagged strip without an estimate raises ``KeyError`` (never left silently at zero)."""
    Np, Tp = np.array(Np, float), np.array(Tp, float)
    for i in np.flatnonzero(np.asarray(flagged, bool)):
        Np[i], Tp[i] = estimates[int(i)]
    return Np, Tp


# ------------------------------------------------------------------------------------------------------------
# CCBlade capture
# ------------------------------------------------------------------------------------------------------------
def _errf(rotor, i, phi, vx, vy):
    return float(rotor._CCBlade__errorFunction(phi, rotor.r[i], rotor.chord[i], rotor.theta[i], rotor.af[i], vx, vy))


def _winds(rotor, uinf, omega, azimuth_deg):
    return rotor._CCBlade__windComponents(uinf, omega, np.deg2rad(azimuth_deg))[:2]


def diagnose(rotor, i, vx, vy, lo_hi=None, nan: bool | None = None) -> dict:
    """Inputs and residuals of strip ``i`` at the inflow ``(vx, vy)`` for the event predicates (README M2); ``lo_hi`` is the bracket ``brentq`` was handed (CCBlade's last try), ``nan`` whether CCBlade printed
    ``NaNs at`` for it (``Np`` NaN after the failed search) or loaded the strip at ``phi_star = 0.0`` silently (finite ``Np``)."""
    lo_hi = [float(x) for x in lo_hi] if lo_hi is not None else [EPS, np.pi / 2]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pts = {"std_lo": EPS, "std_hi": np.pi / 2, "neg_lo": -np.pi / 4, "neg_hi": -EPS, "fb_lo": np.pi / 2, "fb_hi": np.pi - EPS}
        ends = {k: _errf(rotor, i, p, vx, vy) for k, p in pts.items()}
        ends["lo"], ends["hi"] = _errf(rotor, i, lo_hi[0], vx, vy), _errf(rotor, i, lo_hi[1], vx, vy)
        scan = np.array([_errf(rotor, i, p, vx, vy) for p in PHI_SCAN])
    n_pos = len(PHI_POS)
    root = find_sign_change(PHI_SCAN[:n_pos], scan[:n_pos]) or find_sign_change(PHI_SCAN[n_pos:], scan[n_pos:])
    gap = float(rotor.Rtip - rotor.r[i])
    d = {
        "strip": int(i), "r": float(rotor.r[i]), "Rtip": float(rotor.Rtip), "gap": gap, "chord": float(rotor.chord[i]), "theta_deg": float(np.degrees(rotor.theta[i])),
        "precurve": float(rotor.precurve[i]) if getattr(rotor, "precurve", None) is not None else 0.0,
        "presweep": float(rotor.presweep[i]) if getattr(rotor, "presweep", None) is not None else 0.0,
        "Vx": float(vx), "Vy": float(vy), "triple": f"{lo_hi[0]!r} 0.0 {lo_hi[1]!r}", "nan": nan, "errf": ends, "scan_root": bool(root is not None), "scan_root_bracket": root,
    }
    d["cls"] = classify_event(gap, ends, root is not None)
    return d


def capture_call(rotor, uinf, omega, pitch, azimuth, original=None, watch=()):
    """Run ``distributedAeroLoads`` once and return ``(loads, events)``: one diagnosed dict per strip whose root search FAILED (``brentq`` raised ``ValueError``; CCBlade then uses ``phi_star = 0.0``), with
    ``nan`` True when CCBlade also printed ``NaNs at`` (its ``Np`` was NaN: the strip is zeroed) and False when the strip was loaded at ``phi_star = 0`` with a finite ``Np`` (silent: no print, only the
    once-per-process ``UserWarning``).  For the strips in ``watch`` without a failure ``loads['_watch']`` carries gap and bracket-end finiteness (the healthy events of the same strips)."""
    import ccblade.ccblade as ccmod

    orig = original or type(rotor).distributedAeroLoads
    fails: list = []
    real_brentq = ccmod.brentq

    def spy(f, a, b, args=(), **kw):
        try:
            return real_brentq(f, a, b, args=args, **kw)
        except ValueError:
            fails.append((float(args[0]), float(a), float(b), float(args[-2]), float(args[-1])))
            raise

    buf = io.StringIO()
    ccmod.brentq = spy
    try:
        with contextlib.redirect_stdout(buf), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            loads, _ = orig(rotor, uinf, omega, pitch, azimuth)
    finally:
        ccmod.brentq = real_brentq
    printed = {int(m.group(1)) for m in (CEN.NAN_RE.match(ln) for ln in buf.getvalue().splitlines()) if m is not None}
    events = []
    for r, a, b, vx, vy in fails:
        i = int(np.argmin(np.abs(np.asarray(rotor.r) - r)))
        events.append(diagnose(rotor, i, vx, vy, (a, b), nan=i in printed))
    bad = {e["strip"] for e in events}
    loads["_watch"] = []
    if watch:
        vxs, vys = _winds(rotor, uinf, omega, azimuth)
        for i in watch:
            if i not in bad:
                d = diagnose(rotor, i, float(vxs[i]), float(vys[i]))
                loads["_watch"].append({k: d[k] for k in ("strip", "gap", "Vx", "Vy")} | {"ends_finite": {k: bool(np.isfinite(v)) for k, v in d["errf"].items()}, "ends_sign": {k: float(np.sign(v)) for k, v in d["errf"].items()}})
    return loads, events


def robust_strip_load(rotor, i, uinf, omega, azimuth_deg, tip_eps: float | None = None):
    """E2 of README M3: the load of strip ``i`` from a root search over a finite-sign-change scan of ``phi`` ((1e-6, pi/2), then (-pi/4, -1e-6), then (pi/2, pi - 1e-6)), ignoring non-finite residuals.  With
    ``tip_eps`` the tip radius is set to ``r_i + tip_eps`` for this strip only (the limit ``gap -> 0+``).  Returns ``(Np, Tp, phi)`` or ``None`` when no root exists (the scan is log-spaced near phi = 0, see ``PHI_POS``)."""
    from scipy.optimize import brentq

    vx, vy = _winds(rotor, uinf, omega, azimuth_deg)
    vx, vy = float(vx[i]), float(vy[i])
    old = rotor.Rtip
    if tip_eps is not None and rotor.Rtip - rotor.r[i] < tip_eps:
        rotor.Rtip = float(rotor.r[i]) + tip_eps
    try:
        args = (rotor.r[i], rotor.chord[i], rotor.theta[i], rotor.af[i], vx, vy)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for lo, hi in ((EPS, np.pi / 2), (-np.pi / 4, -EPS), (np.pi / 2, np.pi - EPS)):
                grid = np.concatenate([np.geomspace(EPS, 0.1, 400), np.linspace(0.1, hi, 400)[1:]]) if lo == EPS else np.linspace(lo, hi, 400)
                br = find_sign_change(grid, np.array([rotor._CCBlade__errorFunction(p, *args) for p in grid]))
                if br is None:
                    continue
                phi = brentq(lambda p: rotor._CCBlade__errorFunction(p, *args), *br)
                out = rotor._CCBlade__loads(phi, True, *args)
                if np.isfinite(out[2]) and np.isfinite(out[3]):
                    return float(out[2]), float(out[3]), float(phi)
        return None
    finally:
        rotor.Rtip = old


class Recorder:
    """Wraps ``CCBlade.distributedAeroLoads`` for the duration of a ``with`` block: records the events of every call (``self.calls``: list of ``(call_index, events, watch)``), and, with ``repair``, replaces the
    failed strips by ``robust_strip_load`` (``tip_eps`` as given) before CCBlade integrates them: ``repair="nan"`` only the strips CCBlade zeroed (``NaNs at`` printed), ``repair="all"`` also the strips it loaded
    silently at ``phi_star = 0``."""

    def __init__(self, watch=(), repair: str | None = None, tip_eps: float | None = None):
        self.watch, self.repair, self.tip_eps = tuple(watch), repair, tip_eps
        self.calls, self.repaired, self.unrepaired = [], [], []
        self._orig = None

    def __enter__(self):
        from ccblade.ccblade import CCBlade

        self._cls, self._orig = CCBlade, CCBlade.distributedAeroLoads
        rec = self

        def wrapped(rotor, uinf, omega, pitch, azimuth):
            loads, events = capture_call(rotor, uinf, omega, pitch, azimuth, original=rec._orig, watch=rec.watch)
            rec.calls.append((len(rec.calls), events, loads.pop("_watch", [])))
            todo = [e for e in events if rec.repair == "all" or (rec.repair == "nan" and e["nan"])]
            if todo:
                est = {}
                for e in todo:
                    r = robust_strip_load(rotor, e["strip"], uinf, omega, azimuth, tip_eps=rec.tip_eps)
                    if r is None:
                        rec.unrepaired.append({"call": len(rec.calls) - 1, "strip": e["strip"]})
                        est[e["strip"]] = (0.0, 0.0)
                    else:
                        est[e["strip"]] = (r[0], r[1])
                        rec.repaired.append({"call": len(rec.calls) - 1, "strip": e["strip"], "Np": r[0], "Tp": r[1], "phi": r[2]})
                flagged = np.zeros(len(rotor.r), bool)
                flagged[[e["strip"] for e in todo]] = True
                loads["Np"], loads["Tp"] = repair_strips(loads["Np"], loads["Tp"], flagged, est)
            return loads, None

        CCBlade.distributedAeroLoads = wrapped
        return self

    def __exit__(self, *exc):
        self._cls.distributedAeroLoads = self._orig
        return False


# ------------------------------------------------------------------------------------------------------------
# the run
# ------------------------------------------------------------------------------------------------------------
def read_state(run: Path, t: float) -> dict:
    import l5tw_t5_core as C5
    import meshio

    perf = C5.read_csv_columns(run / "results" / "rotor_performance.csv")
    i = int(np.argmin(np.abs(perf["Time [s]"] - t)))
    if abs(perf["Time [s]"][i] - t) > 1e-6:
        raise SystemExit(f"no rotor_performance row at t = {t}")
    m = meshio.read(run / "results" / C5.window_dir_name(t) / "fields.vtu")
    U = np.asarray(m.point_data["U"], float)
    return {"X": np.asarray(m.points, float) - U, "U": U, "VEL": np.asarray(m.point_data["VEL"], float), "angle_deg": float(perf["Angle [deg]"][i])}


def summarize_calls(calls) -> dict:
    ev = [(c, e) for c, evs, _ in calls for e in evs]
    by_cls: dict = {}
    for _c, e in ev:
        by_cls[e["cls"]] = by_cls.get(e["cls"], 0) + 1
    return {
        "n_calls": len(calls),
        "n_events": len(ev),
        "n_events_nan": sum(1 for _, e in ev if e["nan"]),
        "n_events_silent": sum(1 for _, e in ev if not e["nan"]),
        "events_real_azimuth_call": sum(1 for c, _ in ev if c == 0),
        "strips_real_azimuth_call": sorted({e["strip"] for c, e in ev if c == 0}),
        "strips_real_azimuth_call_nan": sorted({e["strip"] for c, e in ev if c == 0 and e["nan"]}),
        "events_per_strip": {int(k): sum(1 for _, e in ev if e["strip"] == k) for k in sorted({e["strip"] for _, e in ev})},
        "by_class": by_cls,
        "triples": {t: sum(1 for _, e in ev if e["triple"] == t) for t in sorted({e["triple"] for _, e in ev})},
    }


def compact_event(c, e) -> dict:
    return {"call": c} | {k: e[k] for k in ("strip", "r", "Rtip", "gap", "chord", "theta_deg", "precurve", "presweep", "Vx", "Vy", "triple", "nan", "cls", "scan_root", "scan_root_bracket")} | {"errf": e["errf"]}


def run(a, stamp) -> dict:
    import l5tw_t58_axial as T58

    run_dir = Path(a.run)
    part, cfg = T58.build_participant(run_dir)
    stamp(f"participant built; bem flags { {k: cfg['bem'].get(k) for k in ('deformed_precurve', 'deformed_presweep', 'deformed_load_direction', 'structural_velocity', 'deformed_radius', 'deformed_twist')} }")
    cen = np.load(a.census) if a.census else None
    watch = tuple(range(a.watch_from, 53))
    out: dict = {"run": str(run_dir), "states": {}, "rigid": None}

    def evaluate(u, vel, angle, **rec_kw):
        part._partner_theta = np.radians(angle)
        with Recorder(watch=watch, **rec_kw) as rec:
            f, res = part._compute_forces(u, vel)
        return rec, f, res

    # ---- the rigid (reference geometry) state: the zero-displacement path of the participant -----------------
    z = np.zeros_like(part._ref_coords)
    rec0, f0, res0 = evaluate(z, None, 0.0)
    out["rigid"] = {"summary": summarize_calls(rec0.calls), "events": [compact_event(c, e) for c, evs, _ in rec0.calls for e in evs],
                    "thrust": res0.thrust, "torque": res0.torque, "power": res0.power, "tip_gap_m": float(part._bem_solver.rotor.Rtip - part._bem_solver.rotor.r[-1]),
                    "Np_tip_strips": [float(x) for x in res0.Np[-3:]]}
    stamp(f"rigid: {out['rigid']['summary']}")
    for t in a.times:
        st = read_state(run_dir, t)
        idx = T58.match_nodes(part._ref_coords, st["X"])
        u, vel = st["U"][idx], st["VEL"][idx]
        rec, _f, res = evaluate(u, vel, st["angle_deg"])
        entry = {"angle_deg": st["angle_deg"], "summary": summarize_calls(rec.calls), "events": [compact_event(c, e) for c, evs, _ in rec.calls for e in evs],
                 "watch_finite_events": [w for _c, _e, ws in rec.calls for w in ws if w["strip"] >= 50][:60],
                 "thrust": res.thrust, "torque": res.torque, "power": res.power, "Np_real": [float(x) for x in res.Np], "Tp_real": [float(x) for x in res.Tp],
                 "r_strip": [float(x) for x in res.r], "repaired": {}}
        for scope, eps in [("nan", a.tip_eps[0]), ("all", a.tip_eps[0])] + [("all", e) for e in a.tip_eps[1:]]:
            rc, _f, rs = evaluate(u, vel, st["angle_deg"], repair=scope, tip_eps=eps)
            entry["repaired"][f"{scope}_eps{eps:g}"] = {"n_repaired": len(rc.repaired), "n_unrepaired": len(rc.unrepaired), "thrust": rs.thrust, "torque": rs.torque, "power": rs.power,
                                                       "Np_real": [float(x) for x in rs.Np], "Tp_real": [float(x) for x in rs.Tp], "repair_records": rc.repaired[:40]}
        if cen is not None:
            k = int(np.argmin(np.abs(cen["t"] - t)))
            stored_flag = cen["zeroed"][k]
            replay_flag = np.zeros(len(stored_flag), bool)
            replay_flag[entry["summary"]["strips_real_azimuth_call_nan"]] = True
            entry["gate_G2_real_azimuth_flags"] = {"stored": np.flatnonzero(stored_flag).tolist(), "replay": np.flatnonzero(replay_flag).tolist(), "equal": bool(np.array_equal(stored_flag, replay_flag))}
            ok = ~(stored_flag | replay_flag)
            npst = cen["Np"][k]
            d = np.asarray(res.Np)[ok] - npst[ok]
            entry["gate_G1_Np_vs_stored"] = {"max_rel": float(np.max(np.abs(d) / np.maximum(np.abs(npst[ok]), 1e-9))), "l2_rel": float(np.linalg.norm(d) / np.linalg.norm(npst[ok]))}
        out["states"][str(t)] = entry
        stamp(f"t={t}: {entry['summary']['n_events']} failures ({entry['summary']['n_events_nan']} NaN) in {entry['summary']['n_calls']} calls, real-azimuth NaN strips {entry['summary']['strips_real_azimuth_call_nan']}; "
              f"G1 {entry.get('gate_G1_Np_vs_stored')} G2 {entry.get('gate_G2_real_azimuth_flags', {}).get('equal')}")
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run", type=Path, required=True)
    ap.add_argument("--census", type=Path, default=None, help="census npz of tools/l5tw_t62_census.py (gates G1 / G2)")
    ap.add_argument("--times", type=float, nargs="+", required=True)
    ap.add_argument("--tip-eps", type=float, nargs="+", default=[1e-9, 1e-3], help="gap limits for the repair of README M3 (first one is the principal)")
    ap.add_argument("--watch-from", type=int, default=44)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    t0 = time.time()

    def stamp(msg):
        print(f"[{time.time() - t0:6.1f} s] {msg}", flush=True)

    doc = run(a, stamp)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1, default=float) + "\n")
    stamp(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
