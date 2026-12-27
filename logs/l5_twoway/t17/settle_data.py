"""T17 settling, step 1: the per-window and per-snapshot time series of the T17 N20 run into settle_series.npz (no analysis here).

    scripts/aeroenv.sh python logs/l5_twoway/t17/settle_data.py <run dir> <rigid.json> <out.npz>

Series (definitions of tools/l5tw_t5_report.run_means / l5tw_t5f_report.common_ours, nothing new):
  per window (dt 0.01, 6000): thrust, torque, power, tip-node edge (Tip Disp X) / flap (Y) / axial (Z), max |u|, production strip twist at r/R 0.6 / 0.8 / 0.95
  (bem_sectional.csv, elastic_twist_mesh_deg, mesh sense), Max Vel from structural_report.csv;
  per solid snapshot (every 2 s, results/<t>/fields.vtu): axis tip flap / edge at z = 117 (blade frame, common definition), rigid-slab twist at 0.6 / 0.8 / 0.95 R.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

REPO = Path("/scratch/leahk/eduardo.donestevez/fem-shell")
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t5d_core as C  # noqa: E402
import l5tw_t5d_defs as D  # noqa: E402
import l5tw_t5f_core as F  # noqa: E402
import l5tw_t5f_report as R  # noqa: E402

RR = ("0.6", "0.8", "0.95")


def main(run: Path, rigid_json: Path, out: Path) -> None:
    rigid = json.loads(rigid_json.read_text())
    rep = C5.read_csv_columns(run / "bem_fsi_results" / "bem_report.csv")
    t = rep["Time [s]"]
    d = {"t": t, "thrust": rep["Thrust [N]"], "torque": rep["Torque [N.m]"], "power": rep["Power [W]"], "tip_edge_node": rep["Tip Disp X [m]"], "tip_flap_node": rep["Tip Disp Y [m]"],
         "tip_axial_node": rep["Tip Disp Z [m]"], "max_disp": rep["Max Disp [m]"]}
    import csv

    with open(run / "results" / "structural_report.csv") as fh:
        rows = list(csv.DictReader(fh))
    d["max_vel"] = np.array([float(r["Max Vel [m/s]"]) for r in rows])
    d["t_vel"] = np.array([float(r["Time [s]"]) for r in rows])
    r_ref = np.asarray(rigid["r_m"], float)
    tw_ref = np.asarray(rigid["twist_ref_deg"], float)
    sense = float(rigid["twist_mesh_to_bem"])
    tw = {x: np.empty(len(t)) for x in RR}
    for i, tt in enumerate(t):
        s = C5.read_csv_columns(run / "bem_fsi_results" / C5.window_dir_name(round(float(tt), 6)) / "bem_sectional.csv")
        prof = C5.elastic_twist_mesh_deg(s["twist[deg]"], tw_ref, sense)
        for x in RR:
            tw[x][i] = C5.at_rR(r_ref, prof, float(x))
    for x in RR:
        d[f"twist_prod_{x}"] = tw[x]
    # snapshots
    kp = np.array(D.of_means(R.OF_RUN)["kp"])
    ts = [float(p.name) for p in (run / "results").iterdir() if p.is_dir() and (p / "fields.vtu").exists()]
    ts = sorted(ts)
    snap = {k: [] for k in ("tip_flap_axis", "tip_edge_axis", *(f"twist_slab_{x}" for x in RR))}
    for s in ts:
        fl = F.snapshot_mean_fields(run, [s])
        X, U = fl["X"], fl["U"]
        sup = np.linalg.norm(U, axis=1) > 0.0
        Xb, Ub = F.blade_frame_fields(X[sup], U[sup], -4.0)
        pr = D.ours_profiles(Xb, Ub, kp)
        snap["tip_flap_axis"].append(C.extrapolate_to(pr["z"], pr["flap"], 117.0))
        snap["tip_edge_axis"].append(C.extrapolate_to(pr["z"], pr["edge"], 117.0))
        for x in RR:
            snap[f"twist_slab_{x}"].append(float(C.interp_profile(pr["z"], pr["rot_deg"], float(x) * C5.R_ROTOR - C5.R_HUB)[0]))
    d["t_snap"] = np.array(ts)
    for k, v in snap.items():
        d["snap_" + k] = np.array(v)
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez(out, **d)
    print(f"written {out}: {len(t)} windows, {len(ts)} snapshots {ts[0]}..{ts[-1]}")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]))
