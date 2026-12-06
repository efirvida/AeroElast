"""L5 two-way T5f (odd/tasks/l5-two-way.md S5 S6, L29): pure helpers of the coned two-way measurement.

* ``kg_rebuilds``: the K_G rebuild events of a ``solid.log`` (``RotorFsi: K_G rebuilt at step <n>, ... def_ratio=<x>``), for the question "did the trigger behave".
* ``blade_frame_fields``: the coned run's mean nodal fields (rotor frame, coned coordinates) in the straight blade frame, where the common definitions of
  ``tools/l5tw_t5d_core.py`` (axis flap / edge, rigid-slab twist) are stated.
* ``snapshot_times`` / ``snapshot_mean_fields`` / ``sampling_error`` / ``main``: the mean nodal fields of a T5f run.  The T5f cases run with ``output.write_vtu: false`` (L30/L31: the per-window
  fields of the T5 runs filled the group quota), so the only nodal fields are the solid's own ``results/<t>/fields.vtu`` every ``write_interval`` (2 s): points = reference + U (reference
  = the coned mesh, constant), ``U`` in the rotor frame, ``F_AERO`` in the INERTIAL frame (rotated by the window angle of ``rotor_performance.csv`` about the rotor axis, as ``rotor.py`` writes it).
  The blade is steady up to a 1P variation (tip displacement +-1 %), so the mean is taken over the ``round(T_rev / 2 s) = 4`` snapshots of the last whole revolution (phase step 0.252 rev, which
  cancels the harmonics 1-3), and ``sampling_error`` bounds the error of that sampling on the per-window tip displacement of ``bem_report.csv``.  ``main`` writes ``X, U, F, strips, times``.
* ``stable_to``: whether a run reached its last window with finite, non-growing tip displacement (the N30 divergence criterion of T5/T5e).
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t5d_core as C  # noqa: E402

_MESH_READY = re.compile(r"\[BEM-FSI\] Mesh ready: (\d+) nodes, (\d+) elements")
_REBUILD = re.compile(r"K_G rebuilt at step (\d+).*?def_ratio=([0-9.eE+-]+)")


def kg_rebuilds(text: str) -> list[tuple[int, float]]:
    """``[(step, def_ratio)]`` of every ``K_G rebuilt`` line of a solid log, in order."""
    return [(int(m.group(1)), float(m.group(2))) for m in _REBUILD.finditer(text)]


def coupling_mesh(text: str) -> tuple[int, int]:
    """``(nodes, elements)`` of the coupling mesh a run's ``fluid.log`` reports (``[BEM-FSI] Mesh ready: <n> nodes, <m> elements``)."""
    m = _MESH_READY.search(text)
    if m is None:
        raise ValueError("no '[BEM-FSI] Mesh ready' line in the log")
    return int(m.group(1)), int(m.group(2))


def blade_frame_fields(X, U, precone_deg: float, center=(0.0, 0.0, -3.97)):
    """``(X_blade, U_blade)`` of coned-mesh points and rotor-frame displacements: ``center + R^T (X - center)`` and ``R^T U``."""
    return C.to_blade_frame_points(X, precone_deg, center), C.to_blade_frame_vectors(U, precone_deg)


T_REV = 60.0 / 7.56
AXIS = (0.0, 1.0, 0.0)
HUB_CENTER = (0.0, 0.0, -3.97)


def snapshot_times(t_end: float, interval: float, t_rev: float = T_REV) -> list[float]:
    """Solid-snapshot times of the last whole revolution: ``t_end - k interval``, ``k = 0 .. round(t_rev / interval) - 1``, ascending (``interval`` = ``output.write_interval``)."""
    n = int(round(t_rev / interval))
    if n < 1 or t_end - (n - 1) * interval < 0:
        raise ValueError(f"{n} snapshots of {interval} s do not fit before t_end {t_end}")
    return [round(t_end - k * interval, 6) for k in range(n)][::-1]


def snapshot_mean_fields(run_dir: Path, times, axis=AXIS, center=HUB_CENTER) -> dict:
    """Mean ``X`` (reference = points - U), ``U`` (rotor frame) and ``F`` (``F_AERO`` rotated back to the rotor frame by the angle of ``rotor_performance.csv`` at each snapshot)."""
    import meshio
    from aeroelast.solvers.fsi.corotational import CoordinateTransforms

    ct = CoordinateTransforms(list(axis), list(center))
    perf = C5.read_csv_columns(Path(run_dir) / "results" / "rotor_performance.csv")
    tp = perf["Time [s]"]
    mx, mu, mf = C.RunningMean(), C.RunningMean(), C.RunningMean()
    for t in times:
        i = int(np.argmin(np.abs(tp - t)))
        if abs(tp[i] - t) > 1e-6:
            raise ValueError(f"no rotor_performance row at t = {t}")
        m = meshio.read(Path(run_dir) / "results" / C5.window_dir_name(t) / "fields.vtu")
        U = np.asarray(m.point_data["U"], float)
        mx.add(np.asarray(m.points, float) - U)
        mu.add(U)
        mf.add(ct.to_rotating(np.asarray(m.point_data["F_AERO"], float), float(np.radians(perf["Angle [deg]"][i]))))
    return {"X": mx.mean(), "U": mu.mean(), "F": mf.mean()}


def sampling_error(report: dict, times, t_end: float, t_rev: float = T_REV) -> dict:
    """Error of the snapshot mean against the whole-revolution mean on the per-window tip displacement of ``bem_report.csv`` (columns ``Tip Disp X/Y/Z [m]``): absolute [m] and
    relative to the component's revolution mean, per component."""
    t = np.asarray(report["Time [s]"], float)
    win = (t > t_end - t_rev + 1e-9) & (t <= t_end + 1e-9)
    snap = np.array([int(np.argmin(np.abs(t - s))) for s in times])
    out = {}
    for c in "XYZ":
        d = np.asarray(report[f"Tip Disp {c} [m]"], float)
        full, part = float(d[win].mean()), float(d[snap].mean())
        out[c] = {"revolution_mean_m": full, "snapshot_mean_m": part, "abs_m": part - full, "rel_pct": C.pct(part, full) if full else float("nan")}
    return out


def main(argv=None) -> int:
    import argparse

    ap = argparse.ArgumentParser(description="mean fields of a T5f run (solid snapshots, last whole revolution): python tools/l5tw_t5f_core.py <run dir> <out.npz>")
    ap.add_argument("run_dir", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--t-end", type=float, default=60.0)
    ap.add_argument("--interval", type=float, default=2.0)
    a = ap.parse_args(argv)
    times = snapshot_times(a.t_end, a.interval)
    fl = snapshot_mean_fields(a.run_dir, times)
    root = a.run_dir / "bem_fsi_results"
    ms = C.RunningMean()
    cols = ("r[m]", "dr[m]", "chord[m]", "twist[deg]", "Np[N/m]", "Tp[N/m]", "Mp[N.m/m]", "alpha[deg]", "W[m/s]", "cl", "cd", "cm")
    for t in C.last_rev_times(a.t_end, T_REV):
        s = C5.read_csv_columns(root / C5.window_dir_name(t) / "bem_sectional.csv")
        ms.add(np.column_stack([s[k] for k in cols]))
    err = sampling_error(C5.read_csv_columns(root / "bem_report.csv"), times, a.t_end)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez(a.out, **fl, strips=ms.mean(), strip_cols=np.array(cols), times=np.array(times))
    print(f"snapshots {times}; {len(fl['X'])} nodes; sum F (rotor frame) = {fl['F'].sum(0)}; max |U| = {np.abs(fl['U']).max(0)}; written {a.out}")
    print("sampling error (tip displacement, snapshot mean vs whole-revolution mean): " + "; ".join(f"{c} {v['abs_m']:+.4f} m ({v['rel_pct']:+.3f} %)" for c, v in err.items()))
    return 0


def stable_to(t, tip_disp, t_end: float, window: float = 5.0, growth: float = 1.05) -> dict:
    """Stability to ``t_end``: the last window reached ``t_end`` (within one sample), every value finite, and the max |tip displacement| of the last ``window`` seconds
    is not more than ``growth`` times that of the ``window`` before (a diverging run grows by orders of magnitude, a settled one by < 1 %)."""
    t = np.asarray(t, float)
    d = np.abs(np.asarray(tip_disp, float))
    last = (t > t_end - window) & (t <= t_end + 1e-9)
    prev = (t > t_end - 2 * window) & (t <= t_end - window)
    finite = bool(np.all(np.isfinite(d)))
    reached = bool(t.size and t.max() >= t_end - 1e-6)
    ratio = float(d[last].max() / d[prev].max()) if last.any() and prev.any() and d[prev].max() > 0 else float("nan")
    return {"reached": reached, "finite": finite, "growth_ratio": ratio, "stable": bool(reached and finite and ratio <= growth)}


if __name__ == "__main__":
    sys.exit(main())
